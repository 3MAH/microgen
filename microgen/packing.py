"""Sphere packing by fast inertial relaxation (FIRE)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt
import pyvista as pv

from . import _meshers
from .rve import Rve


@dataclass(frozen=True)
class SpherePacking:
    """Relaxed sphere centers, physical radii and convergence diagnostics."""

    centers: np.ndarray
    radii: np.ndarray
    rve: Rve
    steps: int
    max_overlap: float

    @property
    def volume_fraction(self) -> float:
        """Sum of sphere volumes divided by the box volume."""
        return float(4 * np.pi / 3 * np.sum(self.radii**3) / np.prod(self.rve.dim))

    def to_meshers_field(self):
        """Build a native sphere union with the RVE periodicity and zero-based IDs."""
        builder = _meshers._load_meshers().ParticleBuilder()
        builder.add_spheres(self.centers, self.radii, np.arange(len(self.radii)))
        builder.set_periodic([self.rve.min_point, self.rve.max_point], self.rve.pbc)
        return builder.build()

    def _mesh(self, generate, options, *, complement: bool):
        if "periodic" in options and not np.array_equal(
            options["periodic"], self.rve.pbc
        ):
            raise ValueError("Meshing periodicity must match the packing RVE")
        options["periodic"] = self.rve.pbc
        bounds = tuple(np.column_stack((self.rve.min_point, self.rve.max_point)).flat)
        field = self.to_meshers_field()
        if complement:
            # Meshers requires finite band endpoints. The field saturates at
            # reach, so the upper bound must strictly exceed it to keep all pores.
            return generate(field, bounds, options, band=(0.0, 2 * field.reach))
        mesh = generate(field, bounds, options)
        if mesh.n_cells:
            _, owners = field.nearest(mesh.cell_centers().points)
            mesh.cell_data["particle_id"] = np.asarray(owners, dtype=np.uint32)
        return mesh

    def generate_volume_mesh(
        self, *, complement: bool = False, **options
    ) -> pv.UnstructuredGrid:
        """Mesh the sphere union or, with complement=True, its surrounding pores.

        Only sphere cells carry particle IDs. The two volumes are meshed
        independently and need not share interface nodes.
        """
        return self._mesh(_meshers.generate_volume, options, complement=complement)

    def generate_surface_mesh(
        self, *, complement: bool = False, **options
    ) -> pv.PolyData:
        """Extract the sphere surface or the closed pore boundary with complement=True.

        For pores, pass volume options. The boundary comes from a Tet4 mesh
        so opposing cap triangles agree. Only sphere triangles carry particle
        IDs. Their direct extraction uses linear crossings for periodic caps
        unless linear=False is given.
        """
        if complement:
            if options.get("order", 1) != 1:
                raise ValueError("Pore surface extraction requires order=1")
            grid = self.generate_volume_mesh(complement=True, **options)
            return _meshers.boundary_surface(grid)
        options.setdefault("linear", any(self.rve.pbc))
        return self._mesh(_meshers.generate_surface, options, complement=False)


def _neighbors(x, radii, dim, periodic, skin):
    """Build a Verlet list in blocks to bound the temporary storage."""
    pairs = []
    for start in range(0, len(x), 256):
        stop = min(start + 256, len(x))
        i, j = np.triu_indices(stop - start, k=start + 1, m=len(x))
        i += start
        delta = x[i] - x[j]
        delta -= dim * np.rint(delta / dim) * periodic
        near = np.sum(delta**2, axis=1) <= (radii[i] + radii[j] + skin) ** 2
        pairs.append(np.array([i[near], j[near]]))
    return np.hstack(pairs)


def _contacts(x, radii, dim, periodic, pairs):
    """Negative gradient of half the sum of squared pair and wall overlaps."""
    i, j = pairs
    delta = x[i] - x[j]
    delta -= dim * np.rint(delta / dim) * periodic
    distance = np.linalg.norm(delta, axis=1)
    overlap = radii[i] + radii[j] - distance
    active = overlap > 0
    if np.any(distance == 0):
        raise ValueError("Coincident sphere centers have no separation direction")
    forces = delta[active] * (overlap[active] / distance[active])[:, None]
    force = np.zeros_like(x)
    np.add.at(force, i[active], forces)
    np.add.at(force, j[active], -forces)
    wall = np.maximum(np.abs(x) + radii[:, None] - dim / 2, 0) * ~periodic
    force -= np.sign(x) * wall
    return force, float(max(overlap.max(initial=0), wall.max()))


def _grade_centers(x, radii, dim, periodic, axis):
    """Allocate initial layers by sphere volume to avoid crowding large grains."""
    order = np.argsort(radii, kind="stable")
    volume = radii[order] ** 3
    depth = (np.cumsum(volume) - volume / 2) / volume.sum()
    if periodic[axis]:
        # Alternate between the two faces, meeting in the middle.
        side = np.where(np.arange(len(order)) % 2, 1, -1)
        position = side * (1 - depth) * dim[axis] / 2
    else:
        limit = dim[axis] / 2 - radii[order]
        position = np.clip((depth - 0.5) * dim[axis], -limit, limit)
    x[order, axis] = position


def pack_spheres(
    rve: Rve,
    radii: npt.ArrayLike,
    *,
    volume_fraction: float | None = None,
    seed: int | None = 0,
    initial_centers: npt.ArrayLike | None = None,
    grading_axis: int | None = None,
    tolerance: float = 1e-8,
    max_steps: int = 10000,
) -> SpherePacking:
    """Relax a random packing with NumPy in double precision.

    Supply one radius per sphere. With a target volume fraction the radii
    are relative sizes, scaled together once before relaxation. Otherwise
    they are physical lengths. The RVE selects periodic or hard walls per
    axis. Initial centers, if provided, are in world coordinates.

    Set ``grading_axis`` to 0, 1 or 2 for x, y or z. At a hard wall,
    sizes increase from the lower face to the upper face. On a periodic
    axis, sizes increase from both faces toward the middle. Grading sets
    initial positions only. FIRE can move spheres across layers and keeps
    the radius order in the returned arrays. Omit ``initial_centers``
    when using grading.

    FIRE (Bitzek et al., doi:10.1103/PhysRevLett.97.170201) minimizes a
    quadratic overlap penalty with unit masses and stiffness. The stopping
    criterion is the largest penetration in units of the smallest diameter.
    Raises RuntimeError if the requested packing fails to converge.
    """
    r = np.array(radii, dtype=float, copy=True)
    if r.ndim != 1 or not r.size or not np.all(np.isfinite(r) & (r > 0)):
        raise ValueError("radii must be a nonempty vector of positive finite lengths")
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("tolerance must be finite and nonnegative")
    if not isinstance(max_steps, (int, np.integer)) or max_steps < 0:
        raise ValueError("max_steps must be a nonnegative integer")
    dim = rve.dim
    if not np.all(np.isfinite([dim, rve.center])):
        raise ValueError("RVE dimensions and center must be finite")
    fraction = 4 * np.pi / 3 * np.sum(r**3) / np.prod(dim)
    if volume_fraction is not None:
        if not 0 < volume_fraction < 1:
            raise ValueError("volume_fraction must be between zero and one")
        r *= np.cbrt(volume_fraction / fraction)
    elif fraction >= 1:
        raise ValueError("Sphere volume exceeds available space")
    if 2 * r.max() > dim.min():
        raise ValueError("A sphere diameter exceeds the smallest box dimension")

    periodic = np.asarray(rve.pbc)
    if grading_axis is not None:
        if (
            not isinstance(grading_axis, (int, np.integer))
            or isinstance(grading_axis, bool)
            or grading_axis not in (0, 1, 2)
        ):
            raise ValueError("grading_axis must be 0, 1 or 2")
        if initial_centers is not None:
            raise ValueError("grading_axis and initial_centers are mutually exclusive")
    if initial_centers is None:
        extent = dim / 2 - r[:, None] * ~periodic
        x = np.random.default_rng(seed).uniform(-extent, extent)
        if grading_axis is not None:
            _grade_centers(x, r, dim, periodic, grading_axis)
    else:
        x = np.asarray(initial_centers, dtype=float)
        if x.shape != (len(r), 3) or not np.isfinite(x).all():
            raise ValueError(
                "initial_centers must contain one finite 3D point per sphere"
            )
        x = x - rve.center

    v = np.zeros_like(x)
    skin = 0.5 * r.mean()
    displacement = np.zeros_like(x)
    dt, alpha, downhill = 0.1, 0.1, 0
    for step in range(max_steps + 1):
        x -= dim * np.floor(x / dim + 0.5) * periodic
        # A pair outside the list cannot touch until one center travels
        # half the skin. Accumulate unwrapped motion across periodic faces.
        if step == 0 or np.max(np.sum(displacement**2, axis=1)) >= (skin / 2) ** 2:
            pairs = _neighbors(x, r, dim, periodic, skin)
            displacement.fill(0)
        force, penetration = _contacts(x, r, dim, periodic, pairs)
        if penetration <= tolerance * 2 * r.min():
            return SpherePacking(x + rve.center, r, rve, step, penetration)
        if step == max_steps or not np.any(force):
            break

        power = np.sum(force * v)
        if power > 0:
            v = (1 - alpha) * v + alpha * np.linalg.norm(v) / np.linalg.norm(
                force
            ) * force
            downhill += 1
            if downhill > 5:
                dt = min(dt * 1.1, 0.5)
                alpha *= 0.99
        elif step:
            v.fill(0)
            dt *= 0.5
            alpha, downhill = 0.1, 0
        v += dt * force
        x += dt * v
        displacement += dt * v

    raise RuntimeError(
        f"FIRE did not converge after {step} steps (max overlap {penetration:.6g})"
    )
