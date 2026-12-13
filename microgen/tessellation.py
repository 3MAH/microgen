"""Convex Voronoi and Laguerre cells in rectangular representative volumes."""

from __future__ import annotations

from functools import cached_property
from itertools import product
from typing import TYPE_CHECKING

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection, KDTree

from .rve import Rve
from .shape.polyhedron import Polyhedron

if TYPE_CHECKING:
    import numpy.typing as npt
    import pyvista as pv

    from .shape.voronoi_foam import VoronoiFoam
    from .shape._types import Field


def _interior(planes: np.ndarray) -> np.ndarray:
    """Find a strict interior point when a weighted site lies outside its cell."""
    if np.all(planes[:, 3] < 0):
        return np.zeros(3)
    # Maximize clearance from the planes. A sufficiently large weight
    # difference can hide a site altogether.
    result = linprog(
        [0, 0, 0, -1],
        A_ub=np.column_stack((planes[:, :3], np.linalg.norm(planes[:, :3], axis=1))),
        b_ub=-planes[:, 3],
        bounds=(None, None),
    )
    if not result.success or result.x[3] <= 0:
        raise ValueError("A weighted site has an empty or degenerate cell")
    return result.x[:3]


def _polygons(hull: HalfspaceIntersection, normals: np.ndarray):
    """Recover outward-oriented polygons from the active planes at each vertex."""
    faces: dict[int, list[int]] = {}
    for vertex, planes in enumerate(hull.dual_facets):
        for plane in planes:
            faces.setdefault(plane, []).append(vertex)
    for plane, ids in faces.items():
        if len(ids) < 3:
            continue
        pts = hull.intersections[ids]
        offset = pts - pts.mean(axis=0)
        normal = normals[plane]
        u = offset[0]
        v = np.cross(normal, u) / np.linalg.norm(normal)
        order = np.argsort(np.arctan2(offset @ v, offset @ u))
        yield plane, np.array(ids)[order]


def _unique(points: np.ndarray) -> np.ndarray:
    """Merge roundoff-level duplicates in coordinates scaled by box lengths."""
    keep = np.ones(len(points), dtype=bool)
    duplicates = KDTree(points).query_pairs(1e-10, output_type="ndarray")
    keep[duplicates[:, 1]] = False
    return np.flatnonzero(keep)


class Tessellation:
    """One convex cell per site, unwrapped around its center on periodic axes.

    Use world coordinates. Each periodic axis includes neighbors across
    both faces. Other axes terminate at the RVE walls. A cell can extend
    outside a periodic face, so it remains a single convex polyhedron.

    :param centers: Array of shape (n, 3).
    :param rve: Box dimensions, origin and per-axis periodicity.
    :param radii: Optional positive sphere radii for a Laguerre diagram.
        Without radii the cells are ordinary Voronoi cells.
    """

    def __init__(
        self, centers: npt.ArrayLike, rve: Rve, *, radii: npt.ArrayLike | None = None
    ) -> None:
        """Intersect the bisector half-spaces for each seed."""
        sites = np.array(centers, dtype=float, copy=True)
        if (
            sites.ndim != 2
            or sites.shape[1] != 3
            or not len(sites)
            or not np.isfinite(sites).all()
        ):
            raise ValueError("centers must be a nonempty finite (n, 3) array")
        if not np.all(np.isfinite([rve.center, rve.dim])):
            raise ValueError("RVE dimensions and center must be finite")
        periodic = np.asarray(rve.pbc)
        local = sites - rve.min_point
        local[:, periodic] %= rve.dim[periodic]
        # A site beyond a hard wall can still own part of the box. Clip
        # its cell with the wall planes, keeping the original seed location.
        if len(np.unique(local, axis=0)) != len(local):
            raise ValueError("centers must be distinct including periodic images")
        weights = np.zeros(len(local))
        if radii is not None:
            r = np.asarray(radii, dtype=float)
            if r.shape != weights.shape or not np.all(np.isfinite(r) & (r > 0)):
                raise ValueError(
                    "radii must contain one positive finite length per site"
                )
            weights = r**2

        self.rve = rve
        self.centers = local + rve.min_point
        self.weights = weights
        self.neighbors: list[set[int]] = []
        self._regions = []
        self.faces: list[np.ndarray] = []
        # The nearest copy of each site in the unwrapped cell is one of
        # these images. Self images bound it to half a period on each side.
        shifts = np.array(list(product(*[(-1, 0, 1) if p else (0,) for p in periodic])))
        images = (local[None, :, :] + shifts[:, None, :] * rve.dim).reshape(-1, 3)
        owners = np.tile(np.arange(len(local)), len(shifts))
        for i, site in enumerate(local):
            lower = np.where(periodic, -rve.dim / 2, -site)
            upper = np.where(periodic, rve.dim / 2, rve.dim - site)
            # In coordinates relative to site i, the power bisector is
            # 2 delta.x <= |delta|^2 + r_i^2 - r_j^2.
            delta = images - site
            offset = (np.sum(delta**2, axis=1) + weights[i] - weights[owners]) / 2
            intersects = np.maximum(delta * lower, delta * upper).sum(axis=1) > offset
            use = (owners != i) & intersects
            normals = np.vstack((-np.eye(3), np.eye(3), delta[use]))
            planes = np.column_stack((normals, np.r_[lower, -upper, -offset[use]]))
            hull = HalfspaceIntersection(planes, _interior(planes))
            vertices = hull.intersections + self.centers[i]
            polygons = []
            neighbors = set()
            others = owners[use]
            for plane, indices in _polygons(hull, normals):
                polygons.append(indices)
                if plane < 6:
                    # Opposite self-image faces describe the same interface.
                    if plane >= 3 and periodic[plane - 3]:
                        continue
                else:
                    other = int(others[plane - 6])
                    neighbors.add(other)
                    if other < i:
                        continue
                self.faces.append(vertices[indices])
            self.neighbors.append(neighbors)
            self._regions.append((vertices, polygons))

    @classmethod
    def from_spheres(
        cls, centers: npt.ArrayLike, radii: npt.ArrayLike, rve: Rve
    ) -> Tessellation:
        """Use squared radii as power weights."""
        return cls(centers, rve, radii=radii)

    @cached_property
    def cells(self) -> list[Polyhedron]:
        """Return the convex cells in input order."""
        return [
            Polyhedron(
                dic={
                    "vertices": list(map(tuple, verts)),
                    "faces": [{"vertices": face.tolist()} for face in polygons],
                }
            )
            for verts, polygons in self._regions
        ]

    @cached_property
    def cell_volumes(self) -> np.ndarray:
        """Return the full volume of each cell, counting periodic pieces once."""
        return np.array([ConvexHull(v - v[0]).volume for v, _ in self._regions])

    def _translations(self, points: np.ndarray) -> np.ndarray:
        """Translations placing points in the primary box, with a roundoff guard."""
        scaled = (points - self.rve.min_point) / self.rve.dim
        return np.floor(scaled + 1e-11) * self.rve.pbc * self.rve.dim

    @cached_property
    def vertices(self) -> np.ndarray:
        """Distinct corner coordinates modulo the box periods."""
        points = np.vstack([v for v, _ in self._regions])
        points -= self._translations(points)
        return points[_unique((points - self.rve.center) / self.rve.dim)]

    @cached_property
    def edges(self) -> np.ndarray:
        """Unique (n, 2, 3) segments with midpoint in the primary box.

        Endpoints stay together across a periodic seam.
        """
        segments = np.vstack(
            [np.stack((f, np.roll(f, 1, axis=0)), axis=1) for f in self.faces]
        )
        segments -= self._translations(segments.mean(axis=1))[:, None, :]
        scaled = (segments - self.rve.center) / self.rve.dim
        # Midpoint plus an unoriented direction distinguishes the different
        # edges between the same two periodic vertices.
        direction = scaled[:, 1] - scaled[:, 0]
        first = np.argmax(np.abs(direction) > 1e-11, axis=1)
        reverse = direction[np.arange(len(direction)), first] < 0
        direction[reverse] *= -1
        keys = np.column_stack((scaled.mean(axis=1), direction))
        return segments[_unique(keys)]

    def partition_mesh(
        self,
        grid: pv.UnstructuredGrid,
        *,
        max_surface_displacement: float | None = None,
        quality_target: float | None = None,
        require_target: bool = True,
    ) -> pv.UnstructuredGrid:
        """Cut a Meshers Tet4 solid into conforming grains.

        The input must lie in this RVE in world coordinates. The output
        stores zero-based site indices in cell data ``grain_id``. Field data
        ``meshers_interfaces`` gives shared triangles oriented from the lower
        to the higher site index in ``meshers_interface_regions``. Empty
        grains keep their site index. Input solution fields are not transferred.

        Periodic axes must match the RVE and span the full box along each
        repeating direction. A grain crossing a seam keeps its site ID.
        On a seam the interface is stored on the lower site's outward face.

        By default the subdivision preserves the input polyhedron. Set
        ``max_surface_displacement=0`` to improve interior elements or give
        a positive travel budget in length units to allow boundary motion.
        This can change both total and individual grain volumes.

        Set ``quality_target`` to request a minimum tetrahedron mean ratio.
        A missed target raises a Meshers error unless ``require_target=False``.
        With a target, field data includes quality statistics and per-site
        volumes under the ``meshers_`` prefix.
        """
        import pyvista as pv

        from ._meshers import _load_meshers

        axes = tuple(f"periodic_pairs_{axis}" in grid.field_data for axis in "xyz")
        if axes != self.rve.pbc:
            raise ValueError("Mesh periodic axes must match the tessellation RVE")
        if not grid.n_cells or not np.all(grid.celltypes == pv.CellType.TETRA):
            raise ValueError("Grain partitioning requires a nonempty Tet4 mesh")
        if {"meshers_parameters", "meshers_constraint_masks"} & set(grid.point_data):
            raise ValueError("Mapped and constrained meshes are unsupported")
        if not {"meshers_boundary_faces", "meshers_boundary_tags"} <= set(
            grid.field_data
        ):
            raise ValueError("The mesh must include Meshers boundary faces and tags")
        points = np.asarray(grid.points, dtype=np.float64)
        lower, upper = self.rve.min_point, self.rve.max_point
        tol = 32 * np.finfo(float).eps * np.maximum(np.abs(lower), np.abs(upper))
        if np.any(points < lower - tol) or np.any(points > upper + tol):
            raise ValueError("The mesh must lie inside the tessellation RVE")
        pairs = []
        for i, axis in enumerate("xyz"):
            if not axes[i]:
                pairs.append(np.empty((0, 2), dtype=np.int64))
                continue
            pair = grid.field_data[f"periodic_pairs_{axis}"]
            if (
                pair.ndim != 2
                or pair.shape[1] != 2
                or not len(pair)
                or not np.issubdtype(pair.dtype, np.integer)
                or pair.min() < 0
                or pair.max() >= len(points)
            ):
                raise ValueError("Invalid periodic node pairs")
            lo, hi = points[pair.T]
            if (
                np.any(np.abs(lo[:, i] - lower[i]) > tol[i])
                or np.any(np.abs(hi[:, i] - upper[i]) > tol[i])
                or np.any(np.abs(hi - lo - np.eye(3)[i] * self.rve.dim) > tol)
            ):
                raise ValueError("Periodic node pairs must span the axis-aligned RVE")
            pairs.append(pair)
        meshers = _load_meshers()
        mesh = meshers.Mesh(
            points=points,
            tetrahedra=grid.cells_dict[pv.CellType.TETRA],
            surface=grid.field_data["meshers_boundary_faces"],
            boundary_tags=grid.field_data["meshers_boundary_tags"],
            periodic_pairs=tuple(pairs),
            diagnostics={},
        )
        grains = meshers.partition_laguerre(
            mesh,
            self.centers,
            self.weights,
            periodic=axes,
            quality_target=quality_target,
            require_target=require_target,
            max_surface_displacement=max_surface_displacement,
        )
        result = pv.UnstructuredGrid(
            {pv.CellType.TETRA: grains.tetrahedra}, grains.points
        )
        result.cell_data["grain_id"] = grains.regions
        result.field_data["meshers_boundary_faces"] = grains.surface
        result.field_data["meshers_boundary_tags"] = grains.boundary_tags
        for i, axis in enumerate("xyz"):
            if axes[i]:
                transform = np.eye(4)
                transform[i, 3] = self.rve.dim[i]
                result.field_data[f"periodic_pairs_{axis}"] = grains.periodic_pairs[i]
                result.field_data[f"periodic_transform_{axis}"] = transform
                result.field_data[f"periodic_shift_{axis}"] = transform[None, :3, 3]
        if quality_target is not None:
            result.field_data["meshers_quality_target"] = np.array([quality_target])
            for name, value in grains.quality(quality_target).items():
                result.field_data[f"meshers_{name}"] = np.atleast_1d(value)
        if len(grains.interfaces):
            result.field_data["meshers_interfaces"] = grains.interfaces
            result.field_data["meshers_interface_regions"] = grains.interface_regions
        return result

    def open_cell_foam(
        self, strut_radius: npt.ArrayLike | Field, *, blend: float | None = None
    ) -> VoronoiFoam:
        """Thicken the unique edges, including overhanging periodic images."""
        from .shape.voronoi_foam import VoronoiFoam

        return VoronoiFoam(tessellation=self, strut_radius=strut_radius, blend=blend)
