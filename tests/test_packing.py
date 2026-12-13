"""Independent checks for the NumPy FIRE relaxation."""

from itertools import product

import numpy as np
import pytest
from scipy.spatial.distance import cdist

from microgen import Rve, pack_spheres


@pytest.mark.parametrize("pbc", list(product([False, True], repeat=3)))
def test_particle_and_wall_gaps(pbc):
    box = Rve(dim=(2, 1.25, 1), center=(1.5, 0, -2), pbc=pbc)
    radii = np.linspace(1, 1.6, 40)
    packed = pack_spheres(box, radii, seed=7, volume_fraction=0.28)
    assert packed.volume_fraction == pytest.approx(0.28)
    assert packed.centers.dtype == packed.radii.dtype == np.float64
    np.testing.assert_allclose(packed.radii / packed.radii[0], radii)
    x, r = packed.centers, packed.radii
    tol = 2e-8 * r.min()
    margin = r[:, None] * np.logical_not(pbc)
    assert np.all(x >= box.min_point + margin - tol)
    assert np.all(x <= box.max_point - margin + tol)
    # Explicit images check the minimum-image implementation independently.
    for image in product(*[(-1, 0, 1) if flag else (0,) for flag in pbc]):
        gap = cdist(x, x + np.array(image) * box.dim) - r[:, None] - r
        if not any(image):
            np.fill_diagonal(gap, np.inf)
        assert gap.min() >= -tol


@pytest.mark.parametrize("axis", [0, 1, 2])
@pytest.mark.parametrize("wrap", [False, True])
def test_graded_packing(axis, wrap):
    box = Rve(dim=np.roll([3, 1, 1], axis), center=(1, 2, 3), pbc=wrap)
    sizes = np.random.default_rng(42).uniform(0.5, 1.5, 120)
    packed = pack_spheres(box, sizes, volume_fraction=0.4, grading_axis=axis)
    np.testing.assert_allclose(packed.radii / packed.radii[0], sizes / sizes[0])
    position = packed.centers[:, axis] - box.center[axis]
    depth = -np.abs(position) if wrap else position
    assert np.corrcoef(depth, sizes)[0, 1] > 0.8
    if wrap:
        for side in (-1, 1):
            assert (
                sizes[position * side > 1].mean() < sizes[np.abs(position) < 0.5].mean()
            )
    assert packed.max_overlap <= 2e-8 * packed.radii.min()
    assert packed.volume_fraction == pytest.approx(0.4)


def test_invalid_grading():
    with pytest.raises(ValueError, match="grading_axis"):
        pack_spheres(Rve(), [0.1], grading_axis=3)
    with pytest.raises(ValueError, match="initial_centers"):
        pack_spheres(Rve(), [0.1], grading_axis=0, initial_centers=[[0, 0, 0]])


def test_seam_pair_and_reproducibility():
    box = Rve()
    x = [[0.45, 0, 0], [-0.45, 0, 0]]
    packed = pack_spheres(box, [0.1, 0.1], initial_centers=x)
    assert packed.steps > 0
    assert np.linalg.norm(packed.centers[0] - packed.centers[1]) <= 0.8 + 1e-8
    np.testing.assert_allclose(packed.centers.mean(axis=0), 0, atol=1e-14)
    kwargs = dict(rve=box, radii=np.full(25, 0.12), seed=3)
    np.testing.assert_array_equal(
        pack_spheres(**kwargs).centers, pack_spheres(**kwargs).centers
    )


def test_failed_relaxation_never_returns_a_packing():
    with pytest.raises(RuntimeError, match="max overlap"):
        pack_spheres(
            Rve(), [0.2, 0.2], initial_centers=[[0, 0, 0], [0.3, 0, 0]], max_steps=0
        )
    # A balanced force at a jammed configuration cannot certify zero overlap.
    with pytest.raises(RuntimeError, match="max overlap"):
        pack_spheres(
            Rve(), [0.35, 0.35], initial_centers=[[0, 0, 0], [0.5, 0, 0]], max_steps=10
        )


@pytest.mark.parametrize("radii", [[], [0.0], [-1], [np.nan], [0.51]])
def test_invalid_sizes(radii):
    with pytest.raises(ValueError):
        pack_spheres(Rve(), radii)


def test_neighbor_blocks():
    # A pair straddling a block boundary must not get lost on rebuild.
    x = np.indices((7, 7, 7)).reshape(3, -1).T / 7 - 0.45
    x[256] = x[255] + [0.02, 0, 0]
    packed = pack_spheres(Rve(), np.full(len(x), 0.04), initial_centers=x)
    assert np.linalg.norm(packed.centers[255] - packed.centers[256]) >= 0.08 - 1e-9
