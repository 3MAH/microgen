"""Open-cell foam built on Voronoi or Laguerre edges."""

from __future__ import annotations

from itertools import product
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt
import pyvista as pv
from scipy.spatial import KDTree

from ..rve import Rve
from ..tessellation import Tessellation
from .shape import Shape

if TYPE_CHECKING:
    from typing import Any

    from microgen.shape import Vector3DType

    from ._types import BoundsType, Field

Array = npt.NDArray[np.float64]


def _edge_images(tessellation: Tessellation, reach: float) -> tuple[Array, np.ndarray]:
    """Include every segment whose blend band can reach the primary box."""
    box = tessellation.rve
    edges = tessellation.edges - box.center
    low, high = edges.min(axis=1), edges.max(axis=1)
    limit = box.dim / 2 + reach
    copies = []
    indices = []
    first = np.ceil((-limit - high.max(axis=0)) / box.dim).astype(int) * box.pbc
    last = np.floor((limit - low.min(axis=0)) / box.dim).astype(int) * box.pbc
    for offset in product(*(range(i, j + 1) for i, j in zip(first, last, strict=True))):
        shift = box.dim * offset
        inside = np.all((low + shift <= limit) & (high + shift >= -limit), axis=1)
        if inside.any():
            copies.append(edges[inside] + shift)
            indices.append(np.flatnonzero(inside))
    return np.vstack(copies), np.concatenate(indices)


def _distance(x: Array, y: Array, z: Array, a: Array, b: Array, radii: Array) -> Array:
    """Minimize distance to the center minus the linearly varying radius."""
    dx, dy, dz = b - a
    x, y, z = x - a[0], y - a[1], z - a[2]
    length2 = dx**2 + dy**2 + dz**2
    start, end = radii
    dr = end - start
    if dr**2 >= length2:
        # The larger endpoint sphere contains the entire sweep.
        t = float(dr > 0)
    else:
        t = (x * dx + y * dy + z * dz) / length2
        if dr:
            radial2 = (x - t * dx) ** 2 + (y - t * dy) ** 2 + (z - t * dz) ** 2
            t += dr * np.sqrt(radial2 / length2 / (length2 - dr**2))
        t = np.clip(t, 0, 1)
    return np.sqrt((x - t * dx) ** 2 + (y - t * dy) ** 2 + (z - t * dz) ** 2) - (
        start + t * dr
    )


def _pair_caps(mesh: pv.PolyData, dim: Array, wrap: Array) -> None:
    """Use the same diagonals on opposing caps, with opposite winding."""
    points = np.asarray(mesh.points)
    faces = mesh.regular_faces.copy()
    for axis in np.flatnonzero(wrap):
        half = dim[axis] / 2
        low, high = (np.flatnonzero(points[:, axis] == side) for side in (-half, half))
        if not len(low) and not len(high):
            continue
        axes = [i for i in range(3) if i != axis]
        low = low[np.lexsort(points[low][:, axes].T)]
        high = high[np.lexsort(points[high][:, axes].T)]
        if not np.array_equal(points[low][:, axes], points[high][:, axes]):
            raise ValueError("Periodic face vertices do not match at this resolution")
        # Contouring from opposite sides can split a planar quad along
        # different diagonals. Replace just the triangles on the high face.
        mapped = np.full(mesh.n_points, -1, dtype=faces.dtype)
        mapped[low] = high
        on_low = np.all(mapped[faces] >= 0, axis=1)
        on_high = np.all(points[:, axis][faces] == half, axis=1)
        faces[on_high] = mapped[faces[on_low, ::-1]]
    mesh.faces = pv.CellArray.from_regular_cells(faces)


def _meshers_surface(grid: pv.UnstructuredGrid) -> pv.PolyData:
    """Keep the original facet order and renumber seam pairs with the points."""
    if not grid.n_cells:
        return pv.PolyData()
    faces = grid.field_data["meshers_boundary_faces"]
    nodes, inverse = np.unique(faces.ravel(), return_inverse=True)
    surface = pv.PolyData.from_regular_faces(grid.points[nodes], inverse.reshape(-1, 3))
    surface.cell_data["meshers_boundary_tags"] = grid.field_data[
        "meshers_boundary_tags"
    ]
    for key in ("meshers_threads", "meshers_evaluator", "meshers_defeaturing_moves"):
        if key in grid.field_data:
            surface.field_data[key] = grid.field_data[key]
    for axis in "xyz":
        name = f"periodic_pairs_{axis}"
        if name in grid.field_data:
            pairs = grid.field_data[name]
            mapped = np.searchsorted(nodes, pairs)
            if np.any(mapped >= len(nodes)) or not np.array_equal(nodes[mapped], pairs):
                raise ValueError("Periodic pair references an interior node")
            surface.field_data[name] = mapped
            for prefix in ("periodic_shift_", "periodic_transform_"):
                key = prefix + axis
                surface.field_data[key] = grid.field_data[key]
    return surface


class VoronoiFoam(Shape):
    """Open-cell foam with rounded struts clipped to a rectangular box.

    Each subdivision of the box contains one randomly displaced site.
    Struts follow the edges shared by Voronoi cells and the box faces.
    Periodic axes wrap the struts across the box. All lengths use the same units.

    :param dim: Box lengths along the local axes.
    :param cell_counts: Number of subdivisions along each axis.
    :param strut_radius: Positive radius, an (N, 2) array indexed like
        ``tessellation.edges``, or a callable of local x, y, z coordinates
        evaluated at wrapped endpoints. Radii vary linearly along each edge.
    :param jitter: Maximum displacement along each axis as a fraction of
        half a subdivision. Zero gives a regular grid, one uses the full cell.
    :param blend: Width of the junction blend. Defaults to the largest radius.
        Zero gives a hard union of round struts.
    :param seed: Random seed for the sites. Use None for a new layout each time.
    :param center: World coordinates of the box center.
    :param orientation: ZXZ Euler angles in degrees.
    :param periodic: Wrap all axes or select each axis separately.
    :param tessellation: Existing cells, overriding the grid and box settings.
    """

    def __init__(
        self,
        dim: Vector3DType = (1, 1, 1),
        cell_counts: tuple[int, int, int] = (3, 3, 3),
        strut_radius: npt.ArrayLike | Field = 0.025,
        *,
        jitter: float = 0.8,
        blend: float | None = None,
        seed: int | None = 0,
        center: Vector3DType = (0, 0, 0),
        orientation: Vector3DType = (0, 0, 0),
        periodic: bool | tuple[bool, bool, bool] = False,
        tessellation: Tessellation | None = None,
    ) -> None:
        """Generate the skeleton once, independently of mesh resolution."""
        if tessellation is not None:
            dim, center = tuple(tessellation.rve.dim), tuple(tessellation.rve.center)
        super().__init__(center=center, orientation=orientation)
        size = np.asarray(dim, dtype=float)
        counts = np.asarray(cell_counts)
        if size.shape != (3,) or not np.all(np.isfinite(size) & (size > 0)):
            raise ValueError("dim must contain three finite positive lengths")
        if counts.shape != (3,) or counts.dtype.kind not in "iu" or np.any(counts < 1):
            raise ValueError("cell_counts must contain three positive integers")
        if not 0 <= jitter <= 1:
            raise ValueError("jitter must be in [0, 1]")
        if blend is not None and (not np.isfinite(blend) or blend < 0):
            raise ValueError("blend must be finite and nonnegative")

        self.dim = tuple(size)
        self.cell_counts = tuple(counts) if tessellation is None else None
        self.jitter = jitter if tessellation is None else None
        self.seed = seed if tessellation is None else None
        if tessellation is None:
            box = Rve(dim=size, center=center, pbc=periodic)
            indices = np.indices(cell_counts).reshape(3, -1).T
            offset = np.random.default_rng(seed).uniform(-0.5, 0.5, indices.shape)
            sites = (indices + 0.5 + jitter * offset) / counts * size + box.min_point
            tessellation = Tessellation(sites, box)
        self.tessellation = tessellation
        self.periodic = tessellation.rve.pbc
        edges = tessellation.edges
        if callable(strut_radius):
            local = edges - tessellation.rve.center
            local -= np.floor(local / size + 0.5) * size * self.periodic
            strut_radius = strut_radius(*np.moveaxis(local, -1, 0))
        radii = np.array(strut_radius, dtype=float, copy=True)
        if radii.shape not in ((), edges.shape[:2]) or not np.all(
            np.isfinite(radii) & (radii > 0)
        ):
            raise ValueError(
                "strut_radius must be a positive finite scalar or an (N, 2) array"
            )
        self.strut_radius = float(radii) if radii.ndim == 0 else radii
        self._max_radius = float(radii.max())
        self.blend = self._max_radius if blend is None else blend
        self._segments, indices = _edge_images(
            tessellation, self._max_radius + max(self.blend, self._max_radius)
        )
        self._radii = np.broadcast_to(radii, edges.shape[:2])[indices]
        x, y, z = size / 2
        self._set_local_frep(
            self._evaluate_local,
            (-x, x, -y, y, -z, z),
            self.dim if all(self.periodic) else None,
        )

    _rebuild_field = Shape._pose_local_frep

    def _sample(self, coords: tuple[Array, Array, Array], *, grid: bool) -> Array:
        """Evaluate only near each strut, on a regular grid or a point cloud."""
        x, y, z = coords
        shape = np.broadcast_shapes(x.shape, y.shape, z.shape)
        if grid:
            axes = [v.ravel() for v in coords]
        else:
            tree = KDTree(np.column_stack(coords))
        # The field saturates outside the blend band. Keep at least one
        # radius of positive values for interpolation across the surface.
        band = max(self.blend, self._max_radius)
        reach = self._max_radius + band
        nearest = np.full(shape, band, dtype=float)
        weights = np.zeros(shape)
        for (a, b), radii in zip(self._segments, self._radii, strict=True):
            if grid:
                lower = np.minimum(a, b) - reach
                upper = np.maximum(a, b) + reach
                idx = tuple(
                    slice(*v.searchsorted([lo, hi]))
                    for v, lo, hi in zip(axes, lower, upper, strict=True)
                )
                local = (x[idx[0]], y[:, idx[1]], z[:, :, idx[2]])
            else:
                idx = tree.query_ball_point(
                    (a + b) / 2, np.linalg.norm(b - a) / 2 + reach
                )
                if not idx:
                    continue
                local = (x[idx], y[idx], z[idx])
            d = _distance(*local, a, b, radii)
            nearest[idx] = np.minimum(nearest[idx], d)
            if self.blend:
                weights[idx] += np.maximum(self.blend - d, 0) ** 2

        # A single contributing strut keeps its exact radius. At junctions
        # the quadratic sum blends all incident struts independent of order.
        if self.blend:
            nearest = np.where(weights > 0, self.blend - np.sqrt(weights), nearest)
        for v, length, wrap in zip(coords, self.dim, self.periodic, strict=True):
            if not wrap:
                np.maximum(nearest, np.abs(v) - length / 2, out=nearest)
        return nearest

    def _evaluate_local(self, x: Array, y: Array, z: Array) -> Array:
        coords = np.broadcast_arrays(x, y, z)
        local = np.column_stack([v.ravel() for v in coords]).astype(float, copy=False)
        local -= np.floor(local / self.dim + 0.5) * self.dim * self.periodic
        return self._sample(tuple(local.T), grid=False).reshape(coords[0].shape)

    def _strut_field(self):
        from microgen._meshers import _load_meshers

        return _load_meshers().StrutField(self._segments, self._radii, blend=self.blend)

    def generate_volume_mesh(
        self,
        bounds: BoundsType | None = None,
        resolution: int = 50,
        *,
        backend: str = "vtk",
        **options: Any,
    ) -> pv.UnstructuredGrid:
        """Mesh the struts, inheriting local periodic axes for Meshers.

        For the complete box, Meshers uses the finite segments and their
        periodic images. The box itself clips the struts at physical walls.
        Set ``cells`` to override the default of ``resolution - 1`` intervals
        per axis. Use ``adapt=True`` for adaptive sizing once the initial
        grid resolves the struts. Explicit world bounds use the general
        shape field and require explicit periodic flags.
        """
        if backend != "meshers" or bounds is not None:
            return super().generate_volume_mesh(
                bounds, resolution, backend=backend, **options
            )

        from microgen._meshers import generate_volume

        return generate_volume(
            self._strut_field(),
            self._local_bounds,
            options,
            default_cells=resolution - 1,
            default_periodic=self.periodic,
            rotation=self.orientation,
            center=self.center,
        )

    def generate_surface_mesh(
        self,
        bounds: BoundsType | None = None,
        resolution: int | None = None,
        *,
        backend: str = "vtk",
        direct: bool = False,
        **options: Any,
    ) -> pv.PolyData:
        """Mesh the foam on a grid aligned with the box.

        By default use at least six samples across a strut diameter.
        Set resolution to specify the number of intervals along the longest
        side. Explicit world bounds use the standard Shape sampling grid.

        With ``backend="meshers"``, return the exterior triangles of a
        linear volume mesh. Resolution and options follow
        :meth:`generate_volume_mesh`. Boundary tags are cell data and
        periodic node pairs index the compact surface points.

        Set ``direct=True`` with Meshers to extract triangles without a
        volume mesh. Accepts Meshers surface options including ``quality``
        and ``reference_points`` in world coordinates.
        """
        if direct:
            if backend != "meshers":
                raise ValueError("direct=True requires backend='meshers'")
            from microgen._meshers import generate_surface

            options.setdefault("cells", 49 if resolution is None else resolution - 1)
            if bounds is not None:
                return generate_surface(self.require_field(), bounds, options)
            options.setdefault("periodic", self.periodic)
            return generate_surface(
                self._strut_field(),
                self._local_bounds,
                options,
                rotation=self.orientation,
                center=self.center,
            )
        if backend == "meshers":
            if options.get("order", 1) != 1:
                raise ValueError("Foam surface extraction requires order=1")
            grid = self.generate_volume_mesh(
                bounds,
                50 if resolution is None else resolution,
                backend=backend,
                **options,
            )
            return _meshers_surface(grid)
        if backend != "vtk":
            raise ValueError(f"Unknown foam surface backend: {backend!r}")
        dim = np.asarray(self.dim)
        if resolution is None:
            resolution = max(2, int(np.ceil(3 * dim.max() / self._radii.min())))
        if not isinstance(resolution, (int, np.integer)) or resolution < 2:
            raise ValueError("resolution must be an integer of at least two")
        if bounds is not None:
            return super().generate_surface_mesh(bounds, resolution)
        counts = np.ceil(dim / dim.max() * resolution).astype(int)
        spacing = dim / counts
        # Sample periodic faces directly. Nonperiodic walls straddle a voxel.
        wrap = np.array(self.periodic, dtype=int)
        origin = -(dim + (1 - wrap) * spacing) / 2
        axes = [
            o + h * np.arange(n + 2)
            for o, h, n in zip(origin, spacing, counts - wrap, strict=True)
        ]
        coords = np.meshgrid(*axes, indexing="ij", sparse=True)
        values = self._sample(coords, grid=True)
        for axis in np.flatnonzero(wrap):
            view = np.moveaxis(values, axis, 0)
            view[-1] = view[0]
        if wrap.any():
            # A positive exterior halo closes the cut struts. Clamp the
            # resulting caps back to the exact box planes after extraction.
            values = np.pad(
                values, np.column_stack((wrap, wrap)), constant_values=dim.max()
            )
            origin -= wrap * spacing
        image = pv.ImageData(dimensions=values.shape, spacing=spacing, origin=origin)
        # Flying Edges points normals toward decreasing values. Use positive
        # inside for extraction, then discard collapsed triangles.
        image["solid"] = -values.ravel(order="F")
        mesh = image.contour([0.0], method="flying_edges")
        # Clamping can bring two cap vertices together on a box edge.
        # Merge them before transforming the mesh to world coordinates.
        points = np.clip(mesh.points, -dim / 2, dim / 2)
        # Flying Edges stores coordinates in float32. If a box endpoint
        # rounds inward, the boundary row must move with its cap.
        for axis in np.flatnonzero(wrap):
            half = dim[axis] / 2
            rounded = np.float32(half)
            if rounded < half:
                coord = points[:, axis]
                coord[coord == rounded] = half
                coord[coord == -rounded] = -half
        mesh.points = points
        mesh = mesh.clean(lines_to_points=False, polys_to_lines=False)
        if wrap.any() and mesh.n_cells:
            _pair_caps(mesh, dim, wrap)
        mesh.points = self.orientation.apply(mesh.points) + self.center
        return mesh
