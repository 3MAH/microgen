"""Meshers support for finite and repeating open-cell foams."""

from types import SimpleNamespace

import numpy as np
import pyvista as pv
import pytest

from microgen import Rve, Tessellation, VoronoiFoam


def test_native_field_and_periodic_override(monkeypatch):
    """Use native struts and honor an explicit override of the periodic axes."""
    meshers = pytest.importorskip("meshers")
    foam = VoronoiFoam(cell_counts=(1, 1, 1), periodic=(False, True, True))
    seen = []

    def generate(field, **options):
        assert isinstance(field, meshers.StrutField)
        seen.append(options["periodic"])
        return SimpleNamespace(
            points=np.empty((0, 3)),
            tetrahedra=np.empty((0, 4), dtype=int),
            surface=np.empty((0, 3), dtype=int),
            boundary_tags=np.empty(0, dtype=np.uint8),
            periodic_pairs=([], [], []),
            periodic_transforms=None,
            parameters=None,
            constraint_masks=None,
            diagnostics={},
        )

    monkeypatch.setattr(meshers, "generate", generate)
    assert not foam.generate_surface_mesh(backend="meshers").n_cells
    foam.generate_volume_mesh(backend="meshers", periodic=(False, False, False))
    assert seen == [foam.periodic, (False, False, False)]


def test_invalid_surface_options():
    """Reject unsupported backends and curved faces before importing Meshers."""
    foam = VoronoiFoam(cell_counts=(1, 1, 1))
    with pytest.raises(ValueError, match="order=1"):
        foam.generate_surface_mesh(backend="meshers", order=2)
    with pytest.raises(ValueError, match="backend"):
        foam.generate_surface_mesh(backend="unknown")
    with pytest.raises(ValueError, match="backend"):
        foam.generate_surface_mesh(direct=True)


def test_direct_tapered_surface_keeps_world_seams(monkeypatch, tmp_path):
    """Direct surfaces never run the volume mesher, even for rotated boxes."""
    meshers = pytest.importorskip("meshers")

    def reject_volume(*args, **kwargs):
        pytest.fail("The direct path requested tetrahedra")

    monkeypatch.setattr(meshers, "generate", reject_volume)
    foam = VoronoiFoam(
        cell_counts=(2, 2, 2),
        jitter=0,
        periodic=(False, True, True),
        strut_radius=lambda x, y, z: 0.095 + 0.06 * x,
        blend=0.055,
        center=(2, 3, 4),
        orientation=(50, 20, 10),
    )
    opts = {"backend": "meshers", "direct": True, "cells": 28}
    surface = foam.generate_surface_mesh(**opts)
    surface.save(tmp_path / "direct.vtp")
    surface = pv.read(tmp_path / "direct.vtp")
    assert surface.n_open_edges == 0
    assert surface.field_data["meshers_maximum_sampled_surface_error"][0] <= 0.01
    assert "periodic_pairs_x" not in surface.field_data
    for i, axis in enumerate("yz", 1):
        low, high = surface.field_data[f"periodic_pairs_{axis}"].T
        shift = foam.orientation.apply(np.eye(3)[i])
        assert len(low) > 0
        np.testing.assert_allclose(
            surface.points[low] + shift, surface.points[high], atol=1e-12
        )
    tags = surface.cell_data["meshers_boundary_tags"]
    wall = np.unique(surface.regular_faces[tags == 0])
    checked = foam.generate_surface_mesh(
        **opts, reference_points=surface.points[wall[::100]]
    )
    assert checked.field_data["meshers_maximum_reference_error"][0] < 1e-10
    with pytest.raises(meshers.MeshingError, match="Reference wall"):
        foam.generate_surface_mesh(**opts, reference_points=np.array([[9.0, 9.0, 9.0]]))


def test_tapered_field_matches_periodic_images():
    pytest.importorskip("meshers")
    foam = VoronoiFoam(
        cell_counts=(2, 2, 2),
        periodic=True,
        jitter=0.7,
        strut_radius=lambda x, y, z: 0.06 + 0.03 * np.cos(2 * np.pi * x),
        blend=0.04,
    )
    points = np.random.default_rng(42).uniform(-0.5, 0.5, (1000, 3))
    expected = foam.evaluate(*points.T)
    np.testing.assert_allclose(foam._strut_field().values(points), expected, atol=1e-13)
    np.testing.assert_allclose(foam.evaluate(*(points + 1).T), expected, atol=1e-13)
    clone = foam.tessellation.open_cell_foam(
        strut_radius=foam.strut_radius, blend=foam.blend
    )
    np.testing.assert_allclose(clone.evaluate(*points.T), expected)


@pytest.mark.parametrize("blend", [0.0, 0.075])
def test_native_laguerre_field(monkeypatch, blend):
    """Compare the segment network sent to Meshers with the original field."""
    from microgen import _meshers

    meshers = pytest.importorskip("meshers")
    box = Rve(dim=(2, 1, 1), pbc=(False, True, True))
    cells = Tessellation.from_spheres(
        [[-0.5, 0.3, 0.1], [0, -0.3, 0.3], [0.5, 0, -0.4]], [0.1, 0.2, 0.3], box
    )
    foam = cells.open_cell_foam(strut_radius=0.05, blend=blend)
    points = np.random.default_rng(42).uniform(box.min_point, box.max_point, (1000, 3))

    def inspect_field(field, bounds, options, **kwargs):
        assert isinstance(field, meshers.StrutField)
        assert kwargs["default_periodic"] == box.pbc
        # Meshers clips the struts at the two bounded ends of the box.
        actual = np.maximum(field.values(points), np.abs(points[:, 0]) - 1)
        np.testing.assert_allclose(actual, foam.evaluate(*points.T), atol=1e-13)
        return pv.UnstructuredGrid()

    monkeypatch.setattr(_meshers, "generate_volume", inspect_field)
    foam.generate_volume_mesh(backend="meshers")


def test_native_foam_surface_and_volume(tmp_path):
    """Check compact surface IDs and matched facets after rotation and export."""
    pytest.importorskip("meshers")
    foam = VoronoiFoam(
        cell_counts=(2, 2, 2),
        jitter=0,
        strut_radius=0.1,
        blend=0.055,
        center=(1, 3, -2),
        orientation=(50, 20, 10),
        periodic=(False, True, True),
    )
    grid = foam.generate_volume_mesh(backend="meshers", cells=16)
    t = grid.points[grid.cells_dict[pv.CellType.TETRA]]
    volumes = np.linalg.det(t[:, 1:] - t[:, :1]) / 6
    assert np.all(volumes > 0)
    surface = foam.generate_surface_mesh(backend="meshers", resolution=17)
    surface.save(tmp_path / "foam.vtp")
    surface = pv.read(tmp_path / "foam.vtp")
    assert surface.field_data["meshers_evaluator"][0] == "native"
    for key in ("meshers_threads", "meshers_defeaturing_moves"):
        np.testing.assert_array_equal(surface.field_data[key], grid.field_data[key])
    assert surface.n_open_edges == 0
    assert surface.volume == pytest.approx(volumes.sum())
    tags = surface.cell_data["meshers_boundary_tags"]
    faces = surface.regular_faces
    np.testing.assert_array_equal(tags, grid.field_data["meshers_boundary_tags"])
    np.testing.assert_allclose(
        surface.points[faces], grid.points[grid.field_data["meshers_boundary_faces"]]
    )
    assert "periodic_pairs_x" not in surface.field_data
    for axis, name in [(1, "y"), (2, "z")]:
        pairs = surface.field_data[f"periodic_pairs_{name}"]
        shift = foam.orientation.apply(np.eye(3)[axis])
        np.testing.assert_allclose(
            surface.field_data[f"periodic_shift_{name}"][0], shift
        )
        np.testing.assert_allclose(
            surface.points[pairs[:, 0]] + shift, surface.points[pairs[:, 1]], atol=1e-12
        )
        lookup = dict(pairs.tolist())
        low, high = faces[tags == 2 * axis + 1], faces[tags == 2 * axis + 2]
        assert len(low) > 0
        assert {tuple(sorted(lookup[int(i)] for i in f)) for f in low} == {
            tuple(sorted(f)) for f in high
        }
