"""Verify conforming Voronoi and Laguerre cuts in a unit tetrahedron."""

import numpy as np
import pytest
import pyvista as pv

from microgen import Rve, Tessellation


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
    with pytest.raises(ValueError, match="nonperiodic"):
        Tessellation([center], Rve(center=center)).partition_mesh(tetrahedron)
    cells = Tessellation([center], Rve(center=center, pbc=False))
    tetrahedron.field_data["periodic_pairs_y"] = np.array([[0, 2]])
    with pytest.raises(ValueError, match="nonperiodic"):
        cells.partition_mesh(tetrahedron)
    del tetrahedron.field_data["periodic_pairs_y"]
    tetrahedron.point_data["meshers_parameters"] = tetrahedron.points
    with pytest.raises(ValueError, match="Mapped"):
        cells.partition_mesh(tetrahedron)
