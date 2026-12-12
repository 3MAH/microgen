"""Analytical cell geometry and independent periodic seam checks."""

from itertools import product

import numpy as np
import pytest
from scipy.spatial import KDTree

from microgen import Rve, Tessellation, VoronoiFoam, pack_spheres


def test_tangent_spheres_power_bisector():
    box = Rve(dim=(6, 4, 4), pbc=False)
    centers = [[-1, 0, 0], [2, 0, 0]]
    plain = Tessellation(centers, box)
    weighted = Tessellation.from_spheres(centers, [2, 1], box)
    # Plane moves from midpoint x=0.5 to the point of tangency x=1.
    np.testing.assert_allclose(plain.cell_volumes, [56, 40])
    np.testing.assert_allclose(weighted.cell_volumes, [64, 32])
    assert weighted.neighbors == [{1}, {0}]
    assert weighted.cells[0].evaluate(1.0, 0.0, 0.0) == pytest.approx(0)
    assert len(weighted.faces) == 11
    assert len(weighted.vertices) == 12
    assert len(weighted.edges) == 20


def test_weighted_cells_reconstruct_box():
    box = Rve(center=(0.5, 0.5, 0.5), pbc=False)
    sizes = np.random.default_rng(42).uniform(0.7, 1.3, 100)
    spheres = pack_spheres(box, sizes, volume_fraction=0.4)
    d = Tessellation.from_spheres(spheres.centers, spheres.radii, box)
    assert len(d.cells) == 100
    assert d.cell_volumes.sum() == pytest.approx(1, abs=1e-12)
    # Every corner belongs to its cell's generator under the power metric.
    for i, cell in enumerate(d.cells):
        delta = np.asarray(cell.dic["vertices"])[:, None] - spheres.centers
        power = np.sum(delta**2, axis=2) - spheres.radii**2
        np.testing.assert_allclose(power[:, i], power.min(axis=1), atol=1e-12)


@pytest.mark.parametrize("pbc", list(product([False, True], repeat=3)))
def test_mixed_boundaries_and_equal_weights(pbc):
    box = Rve(dim=(2, 1, 1), center=(1, 2, 3), pbc=pbc)
    x = np.random.default_rng(42).uniform(box.min_point, box.max_point, (15, 3))
    plain = Tessellation(x, box)
    equal = Tessellation.from_spheres(x, np.full(len(x), 0.1), box)
    assert np.all(plain.cell_volumes > 0)
    assert np.sum(plain.cell_volumes) == pytest.approx(2, abs=1e-12)
    np.testing.assert_allclose(plain.cell_volumes, equal.cell_volumes, atol=1e-13)
    for i, neighbors in enumerate(plain.neighbors):
        assert all(i in plain.neighbors[j] for j in neighbors)
    foam = plain.open_cell_foam(0.06)
    samples = np.random.default_rng(17).uniform(box.min_point, box.max_point, (200, 3))
    translated = samples + box.dim * np.array([2, -1, 3]) * pbc
    np.testing.assert_allclose(
        foam.evaluate(*samples.T), foam.evaluate(*translated.T), atol=1e-13
    )


def test_periodic_grid_counts_and_wrapping():
    foam = VoronoiFoam(cell_counts=(3, 3, 3), periodic=True, jitter=0)
    d = foam.tessellation
    assert foam.period == (1, 1, 1)
    assert (len(d.vertices), len(d.edges), len(d.faces)) == (27, 81, 81)
    np.testing.assert_allclose(d.cell_volumes, 1 / 27)
    np.testing.assert_allclose(
        np.linalg.norm(d.edges[:, 0] - d.edges[:, 1], axis=1), 1 / 3
    )
    shifted = Tessellation(d.centers + [1, -2, 3], d.rve)
    np.testing.assert_allclose(shifted.cell_volumes, d.cell_volumes)


@pytest.mark.parametrize(
    ("weighted", "grading_axis"), [(False, None), (True, None), (True, 0)]
)
def test_periodic_mesh_pairs(weighted, grading_axis):
    box = Rve(dim=(2, 1, 1), pbc=(grading_axis is None, True, True))
    packing = pack_spheres(
        box, np.linspace(0.7, 1.3, 24), volume_fraction=0.43, grading_axis=grading_axis
    )
    d = Tessellation(packing.centers, box, radii=packing.radii if weighted else None)
    assert len(d.vertices) - len(d.edges) + len(d.faces) == len(d.cells)
    assert d.cell_volumes.sum() == pytest.approx(2, abs=1e-12)
    mesh = d.open_cell_foam(0.045).generate_surface_mesh(resolution=112)
    assert mesh.is_all_triangles and mesh.n_open_edges == 0
    assert len(np.unique(mesh.points, axis=0)) == mesh.n_points
    for axis, periodic in enumerate(box.pbc):
        # Only bounded faces contribute wall edges to the strut network.
        for side in (box.min_point[axis], box.max_point[axis]):
            on_face = np.isclose(d.edges[:, :, axis], side, atol=1e-12, rtol=0)
            assert np.any(on_face.all(axis=1)) == (not periodic)
        if not periodic:
            continue
        a, b = (
            np.delete(mesh.points[mesh.points[:, axis] == face[axis]], axis, axis=1)
            for face in (box.min_point, box.max_point)
        )
        assert len(a) == len(b) > 0
        assert KDTree(a).query(b)[0].max() < 1e-10
        assert KDTree(b).query(a)[0].max() < 1e-10
        triangles = mesh.points[mesh.regular_faces]
        caps = []
        for side in (box.min_point[axis], box.max_point[axis]):
            cap = triangles[np.all(triangles[:, :, axis] == side, axis=1)]
            caps.append(
                {tuple(sorted(map(tuple, tri))) for tri in np.delete(cap, axis, axis=2)}
            )
        assert caps[0] == caps[1]


def test_invalid_sites():
    with pytest.raises(ValueError, match="distinct"):
        Tessellation([[0, 0, 0], [1, 0, 0]], Rve())
    with pytest.raises(ValueError, match="empty"):
        Tessellation.from_spheres([[0, 0, 0], [0.2, 0, 0]], [10, 1], Rve())
    with pytest.raises(ValueError, match="radii"):
        Tessellation.from_spheres([[0, 0, 0]], [-1], Rve())


def test_nonbinary_box_lengths():
    box = Rve(dim=(1.8, 0.9, 0.7), center=(1.1, 0.3, -0.5))
    foam = VoronoiFoam(
        dim=box.dim,
        center=box.center,
        periodic=True,
        cell_counts=(5, 3, 2),
        strut_radius=0.05,
    )
    mesh = foam.generate_surface_mesh(resolution=112)
    assert mesh.n_open_edges == 0
    for axis in range(3):
        sides = [
            np.delete(mesh.points[mesh.points[:, axis] == face[axis]], axis, axis=1)
            for face in (box.min_point, box.max_point)
        ]
        assert len(sides[0]) == len(sides[1]) > 0
        assert KDTree(sides[0]).query(sides[1])[0].max() < 1e-10
