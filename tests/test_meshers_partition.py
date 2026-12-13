"""Verify conforming Voronoi and Laguerre cuts in a unit tetrahedron."""

import numpy as np
import pytest
import pyvista as pv

from microgen import Rve, Tessellation, Tpms
from microgen.shape.surface_functions import gyroid


@pytest.fixture
def tetrahedron():
    """Make all four exterior triangles identifiable after subdivision."""
    points = np.vstack((np.zeros(3), np.eye(3)))
    grid = pv.UnstructuredGrid({pv.CellType.TETRA: np.arange(4)[None, :]}, points)
    grid.field_data["meshers_boundary_faces"] = np.array(
        [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]], dtype=np.int64
    )
    grid.field_data["meshers_boundary_tags"] = np.arange(4, dtype=np.uint8)
    return grid


@pytest.mark.parametrize(("radii", "cut"), [(None, 0.5), ([0.1, 0.3], 0.42)])
def test_shared_power_plane(tetrahedron, radii, cut, tmp_path):
    """The right-hand tetrahedron has edge length 1 minus the power cut."""
    pytest.importorskip("meshers")
    box = Rve(center=(0.5, 0.5, 0.5), pbc=False)
    cells = Tessellation([[0.25, 0, 0], [0.75, 0, 0]], box, radii=radii)
    mesh = cells.partition_mesh(tetrahedron)
    mesh.save(tmp_path / "grains.vtu")
    mesh = pv.read(tmp_path / "grains.vtu")
    t = mesh.points[mesh.cells_dict[pv.CellType.TETRA]]
    volumes = np.linalg.det(t[:, 1:] - t[:, :1]) / 6
    assert np.all(volumes > 0)
    assert volumes.sum() == pytest.approx(1 / 6)
    ids = mesh.cell_data["grain_id"]
    assert volumes[ids == 1].sum() == pytest.approx((1 - cut) ** 3 / 6)
    faces = mesh.field_data["meshers_interfaces"]
    assert len(faces) > 0
    assert set(mesh.field_data["meshers_boundary_tags"]) == set(range(4))
    for face, pair in zip(
        faces, mesh.field_data["meshers_interface_regions"], strict=True
    ):
        np.testing.assert_array_equal(pair, [0, 1])
        a, b, c = mesh.points[face]
        np.testing.assert_allclose(mesh.points[face, 0], cut)
        assert np.cross(b - a, c - a)[0] > 0
        incident = np.isin(mesh.cells_dict[pv.CellType.TETRA], face).sum(axis=1) == 3
        np.testing.assert_array_equal(np.sort(ids[incident]), pair)


def test_partition_rejects_unsupported_mesh_metadata(tetrahedron):
    """Never drop periodic seams, mapped coordinates or constraints."""
    center = (0.5, 0.5, 0.5)
    with pytest.raises(ValueError, match="periodic axes"):
        Tessellation([center], Rve(center=center)).partition_mesh(tetrahedron)
    cells = Tessellation([center], Rve(center=center, pbc=False))
    tetrahedron.field_data["periodic_pairs_y"] = np.array([[0, 2]])
    with pytest.raises(ValueError, match="periodic axes"):
        cells.partition_mesh(tetrahedron)
    del tetrahedron.field_data["periodic_pairs_y"]
    tetrahedron.point_data["meshers_parameters"] = tetrahedron.points
    with pytest.raises(ValueError, match="Mapped"):
        cells.partition_mesh(tetrahedron)


@pytest.mark.parametrize("periodic", [(True, False, True), (True, True, True)])
def test_periodic_power_cells_and_seams(tmp_path, periodic):
    """Rebuild the power distances and face maps after a VTU round trip."""
    pytest.importorskip("meshers")
    box = Rve(center=(2, -1, 0), pbc=periodic)
    sheet = Tpms(gyroid, center=box.center, offset=0.5).generate_volume_mesh(
        backend="meshers", cells=16, periodic=box.pbc, type_part="sheet"
    )
    sites = box.min_point + np.random.default_rng(42).random((5, 3))
    cells = Tessellation.from_spheres(sites, np.linspace(0.06, 0.1, 5), box)
    mesh = cells.partition_mesh(sheet)
    mesh.save(tmp_path / "periodic.vtu")
    mesh = pv.read(tmp_path / "periodic.vtu")
    assert mesh.volume == pytest.approx(sheet.volume, abs=1e-12)
    delta = mesh.points[:, None] - sites
    delta -= np.rint(delta) * periodic
    power = (delta**2).sum(axis=2) - cells.weights
    tets = mesh.cells_dict[pv.CellType.TETRA]
    np.testing.assert_allclose(
        power[tets, mesh["grain_id"][:, None]], power.min(axis=1)[tets], atol=1e-12
    )
    faces = mesh.field_data["meshers_boundary_faces"]
    tags = mesh.field_data["meshers_boundary_tags"]
    for i, axis in enumerate("xyz"):
        key = f"periodic_pairs_{axis}"
        if not periodic[i]:
            assert key not in mesh.field_data
            continue
        pairs = mesh.field_data[key]
        shift = mesh.field_data[f"periodic_shift_{axis}"][0]
        np.testing.assert_allclose(shift, np.eye(3)[i])
        np.testing.assert_allclose(
            mesh.points[pairs[:, 0]] + shift, mesh.points[pairs[:, 1]], atol=1e-12
        )
        lookup = dict(pairs.tolist())
        low, high = faces[tags == 2 * i + 1], faces[tags == 2 * i + 2]
        assert len(low) > 0
        assert {tuple(sorted(lookup[j] for j in f)) for f in low} == {
            tuple(sorted(f)) for f in high
        }
    larger = Rve(center=box.center, dim=2, pbc=periodic)
    with pytest.raises(ValueError, match="span"):
        Tessellation(sites, larger).partition_mesh(sheet)


def test_quality_target_is_strict_by_default(tetrahedron):
    meshers = pytest.importorskip("meshers")
    cells = Tessellation(
        [[0.25, 0, 0], [0.75, 0, 0]], Rve(center=(0.5,) * 3, pbc=False)
    )
    with pytest.raises(meshers.MeshingError, match="worst cell"):
        cells.partition_mesh(tetrahedron, quality_target=1)
    mesh = cells.partition_mesh(tetrahedron, quality_target=1, require_target=False)
    assert mesh.field_data["meshers_below_threshold"][0] > 0
    assert 0 < mesh.field_data["meshers_minimum_mean_ratio"][0] < 1
    assert mesh.field_data["meshers_minimum_signed_volume"][0] > 0
    np.testing.assert_allclose(
        mesh.field_data["meshers_grain_volumes"], [7 / 48, 1 / 48]
    )
