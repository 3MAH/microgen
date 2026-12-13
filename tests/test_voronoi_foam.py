"""Geometry and mesh checks for bounded open-cell foam."""

import numpy as np
import pytest
import pyvista as pv
from scipy.spatial.transform import Rotation

from microgen import Box, VoronoiFoam


def test_regular_grid_struts_and_openings():
    """With zero jitter, interior edges follow the coordinate axes."""
    foam = VoronoiFoam(dim=(2, 2, 2), cell_counts=(2, 2, 2), strut_radius=0.1, jitter=0)
    y = np.array([0, 0.05, 0.1, 0.15])
    np.testing.assert_allclose(foam.evaluate(0.5, y, 0), y - 0.1, atol=1e-14)
    # A pore center line stays open through both ends and the middle.
    assert np.all(foam.evaluate(np.linspace(-1, 1, 101), 0.5, 0.5) > 0)
    assert foam.evaluate(1.01, 0, 0) > 0


def test_junction_blend():
    """Rounding fills the corner between perpendicular struts."""
    params = dict(dim=(2, 2, 2), cell_counts=(2, 2, 2), strut_radius=0.1, jitter=0)
    sharp = VoronoiFoam(**params, blend=0)
    rounded = VoronoiFoam(**params, blend=0.1)
    assert sharp.evaluate(0.11, 0.11, 0) > 0
    assert rounded.evaluate(0.11, 0.11, 0) < 0


def test_one_cell_volume():
    """Twelve quarter cylinders minus the overlap at eight corners."""
    radius = 0.15
    foam = VoronoiFoam(cell_counts=(1, 1, 1), strut_radius=radius, blend=0)
    mesh = foam.generate_surface_mesh(resolution=80)
    expected = 3 * np.pi * radius**2 - 8 * np.sqrt(2) * radius**3
    assert mesh.volume == pytest.approx(expected, rel=0.01)


def test_seed_and_pose():
    """The same seed preserves a layout under rotation and translation."""
    params = dict(dim=(3, 2, 2), cell_counts=(3, 2, 2), strut_radius=0.1)
    foam = VoronoiFoam(**params, seed=7)
    moved = VoronoiFoam(**params, seed=7, center=(2, 3, 4), orientation=(90, 0, 0))
    x, y, z = np.random.default_rng(42).uniform(-1, 1, (3, 200))
    field = foam.evaluate(x, y, z)
    np.testing.assert_allclose(moved.evaluate(2 - y, 3 + x, 4 + z), field, atol=1e-14)
    transformed = foam.rotate(Rotation.from_euler("z", 90, degrees=True))
    transformed.translate((2, 3, 4), inplace=True)
    np.testing.assert_allclose(
        transformed.evaluate(2 - y, 3 + x, 4 + z), field, atol=1e-14
    )
    assert transformed.bounds == pytest.approx(moved.bounds)
    assert not np.allclose(field, VoronoiFoam(**params, seed=8).evaluate(x, y, z))
    assert moved.bounds == pytest.approx((1, 3, 1.5, 4.5, 3, 5))
    np.testing.assert_allclose(
        moved.generate_surface_mesh().bounds, moved.bounds, atol=1e-6
    )
    assert (foam - Box(dim=(1, 1, 1))).evaluate(0, 0, 0) > 0


def test_stl_round_trip(tmp_path):
    """The surface encloses one connected solid with open windows."""
    foam = VoronoiFoam(dim=(3, 2, 2), cell_counts=(3, 2, 2), strut_radius=0.1, seed=42)
    mesh = foam.generate_surface_mesh()
    assert mesh.is_all_triangles
    path = tmp_path / "foam.stl"
    mesh.save(path)
    restored = pv.read(path)
    assert restored.n_open_edges == 0
    assert restored.connectivity()["RegionId"].max() == 0
    a, b, c = restored.points[restored.regular_faces].astype(float).transpose(1, 0, 2)
    signed_volume = np.sum(a * np.cross(b, c)) / 6
    assert 0 < signed_volume < 12
    np.testing.assert_allclose(restored.bounds, foam.bounds, atol=1e-6)


@pytest.mark.parametrize(
    ("parameter", "value"),
    [
        ("dim", (1, 0, 1)),
        ("dim", (1, 1, np.inf)),
        ("cell_counts", (2, 3)),
        ("cell_counts", (1, 0, 1)),
        ("cell_counts", (1.5, 2, 3)),
        ("jitter", 1.1),
        ("strut_radius", 0),
        ("blend", -0.01),
    ],
)
def test_invalid_parameters(parameter, value):
    with pytest.raises(ValueError, match=parameter):
        VoronoiFoam(**{parameter: value})


def test_tapered_strut_matches_envelope_and_end_caps():
    """A linear radius sweep is tangent to the analytic cone between its caps."""
    from microgen.shape.voronoi_foam import _distance

    a, b = np.zeros(3), np.array([1.0, 0.0, 0.0])
    radii = np.array([0.1, 0.3])
    y = 0.2 / np.sqrt(1 - 0.2**2)
    assert _distance(0.5, y, 0.0, a, b, radii) == pytest.approx(0)
    assert _distance(1.3, 0.0, 0.0, a, b, radii) == pytest.approx(0)
    assert _distance(-0.1, 0.0, 0.0, a, b, np.array([0.1, 1.2])) == pytest.approx(-0.1)


def test_graded_vtk_foam_and_invalid_radii():
    foam = VoronoiFoam(
        cell_counts=(2, 2, 2),
        jitter=0,
        periodic=(False, True, True),
        strut_radius=lambda x, y, z: 0.08 + 0.05 * x,
    )
    surface = foam.generate_surface_mesh(resolution=48)
    assert surface.n_open_edges == 0 and surface.volume > 0
    for invalid in [np.ones((2, 2)), lambda x, y, z: x, lambda x, y, z: np.nan]:
        with pytest.raises(ValueError, match="strut_radius"):
            foam.tessellation.open_cell_foam(invalid)
