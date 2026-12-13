"""Check native sphere unions, triangle patches and shared CAD interfaces."""

import numpy as np
import pytest
import pyvista as pv

from microgen import Rve, mesh_assembly, pack_spheres, remesh_patches
from microgen.cad import make_box, make_compound

pytest.importorskip("meshers")


def test_particle_union():
    """A sphere crossing the x seam retains its ID and both pieces of its volume."""
    box = Rve(center=(2.5, 0.5, 0.5), pbc=(True, False, False))
    packing = pack_spheres(
        box, [0.2, 0.15], initial_centers=[[2.05, 0.5, 0.5], [2.5, 0.5, 0.5]]
    )
    distances, ids = packing.to_meshers_field().nearest(
        [[2.95, 0.5, 0.5], [2.5, 0.5, 0.5]]
    )
    np.testing.assert_allclose(distances, [-0.1, -0.15])
    assert ids == [0, 1]
    volume = packing.generate_volume_mesh(cells=32)
    surface = packing.generate_surface_mesh(cells=48)
    for mesh in (volume, surface):
        assert set(mesh.cell_data["particle_id"]) == {0, 1}
        pairs = mesh.field_data["periodic_pairs_x"]
        shifts = mesh.points[pairs[:, 1]] - mesh.points[pairs[:, 0]]
        np.testing.assert_allclose(shifts - [1, 0, 0], 0, atol=1e-12)
        assert "periodic_pairs_y" not in mesh.field_data
        assert mesh.volume == pytest.approx(packing.volume_fraction, rel=0.02)
    assert surface.n_open_edges == 0
    low_to_high = dict(surface.field_data["periodic_pairs_x"])
    tags = surface.cell_data["meshers_boundary_tags"]
    low = {
        tuple(sorted(low_to_high[j] for j in face))
        for face in surface.regular_faces[tags == 1]
    }
    high = {tuple(sorted(face)) for face in surface.regular_faces[tags == 2]}
    assert low == high and low
    for index, radius in enumerate(packing.radii):
        subset = volume.extract_cells(volume.cell_data["particle_id"] == index)
        assert subset.volume == pytest.approx(4 * np.pi * radius**3 / 3, rel=0.02)
    with pytest.raises(ValueError, match="periodicity"):
        packing.generate_volume_mesh(periodic=(False,) * 3)


def test_pore_space():
    """Keep the entire box outside a sphere, including the field's flat far side."""
    box = Rve(center=(2.5, 0.5, 0.5), pbc=(True, False, False))
    packing = pack_spheres(box, [0.2], initial_centers=[[2.05, 0.5, 0.5]])
    volume = packing.generate_volume_mesh(cells=20, complement=True)
    surface = packing.generate_surface_mesh(cells=20, complement=True)
    faces = volume.field_data["meshers_boundary_faces"]
    np.testing.assert_allclose(
        surface.points[surface.regular_faces], volume.points[faces]
    )
    sphere_volume = 4 * np.pi * 0.2**3 / 3
    for mesh in (volume, surface):
        assert "particle_id" not in mesh.cell_data
        assert 1 - mesh.volume == pytest.approx(sphere_volume, rel=0.02)
        pairs = mesh.field_data["periodic_pairs_x"]
        shifts = mesh.points[pairs[:, 1]] - mesh.points[pairs[:, 0]]
        np.testing.assert_allclose(shifts - [1, 0, 0], 0, atol=1e-12)
        assert "periodic_pairs_y" not in mesh.field_data
    assert surface.n_open_edges == 0
    assert volume.find_containing_cell([2.5, 0.1, 0.1]) >= 0
    assert volume.find_containing_cell([2.05, 0.5, 0.5]) == -1
    assert volume.find_containing_cell([2.95, 0.5, 0.5]) == -1
    with pytest.raises(ValueError, match="order=1"):
        packing.generate_surface_mesh(complement=True, order=2)


def test_nonperiodic_packing():
    """Direct analytic extraction also works for a centered nonperiodic sphere."""
    packing = pack_spheres(Rve(pbc=False), [0.24], initial_centers=[[0, 0, 0]])
    surface = packing.generate_surface_mesh(cells=24)
    assert surface.volume == pytest.approx(packing.volume_fraction, rel=0.02)
    assert np.all(surface.cell_data["particle_id"] == 0)


def test_remesh_patches():
    """The diagonal separates the same two half-squares after refinement."""
    points = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
    surface = pv.PolyData.from_regular_faces(points, [[0, 1, 2], [0, 2, 3]])
    surface.cell_data["region"] = [7, 11]
    result = remesh_patches(surface, patches="region", length=0.25)
    assert result.n_cells > surface.n_cells
    assert result.field_data["meshers_maximum_coverage_error"][0] == pytest.approx(0)
    for label in (7, 11):
        patch = result.extract_cells(result.cell_data["region"] == label)
        assert patch.area == pytest.approx(0.5)
        x, y, _ = patch.points.T
        assert np.all(x >= y) if label == 7 else np.all(x <= y)
    surface.cell_data["region"] = [-1, 7]
    with pytest.raises(ValueError, match="integer label"):
        remesh_patches(surface, patches="region", length=0.25)
    surface.field_data["periodic_pairs_x"] = [[0, 1]]
    with pytest.raises(ValueError, match="periodic"):
        remesh_patches(surface, patches="region", length=0.25)


@pytest.mark.parametrize("from_file", [True, False])
def test_assembly(from_file, tmp_path):
    """Two boxes meet on one shared, tagged square at x=2 mm."""
    pytest.importorskip("OCP")
    boxes = make_compound([make_box((2, 1, 1), (x, 0.5, 0.5)) for x in (1, 3)])
    if from_file:
        path = tmp_path / "boxes.step"
        boxes.export_step(path)
        boxes = path
    grid = mesh_assembly(boxes, size=0.5)
    grid.save(tmp_path / "boxes.vtu")
    grid = pv.read(tmp_path / "boxes.vtu")
    tetra = grid.points[grid.cells_dict[pv.CellType.TETRA]]
    volumes = np.linalg.det(tetra[:, 1:] - tetra[:, :1]) / 6
    assert np.all(volumes > 0)
    for index in (0, 1):
        assert volumes[grid.cell_data["solid_id"] == index].sum() == pytest.approx(2)
    tags = grid.field_data
    faces = tags["meshers_interfaces"]
    assert len(faces) == 8
    np.testing.assert_allclose(grid.points[faces, 0], 2)
    assert np.all(tags["meshers_interface_solids"] == [0, 1])
    for face in faces:
        incident = np.isin(grid.cells_dict[pv.CellType.TETRA], face).sum(axis=1) == 3
        assert sorted(grid.cell_data["solid_id"][incident]) == [0, 1]
    boundary = set(tags["meshers_boundary_tags"])
    assert boundary | set(tags["meshers_interface_tags"].flat) == set(range(1, 13))
