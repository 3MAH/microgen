"""Check field interchange against analytic solids and the upstream readers."""

import os
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest

from microgen import Phase, Tpms, surface_functions
from microgen.field_io import read_implicit, read_vdb, write_vdb


def test_ntop_field_adapter(monkeypatch, tmp_path):
    class Body:
        bounding_box = SimpleNamespace(
            min=(-0.01, -0.02, -0.03), max=(0.01, 0.02, 0.03)
        )

        def field(self, points):
            assert points.ndim == 2 and points.shape[1] == 3
            assert points.dtype == np.float64 and points.flags.c_contiguous
            return np.linalg.norm(points, axis=1) - 0.005

    path = tmp_path / "sphere.implicit"

    def load(filename):
        assert filename == str(path)
        return Body()

    ntop = ModuleType("ntop")
    ntop.core = ModuleType("ntop.core")
    ntop.core.load = load
    monkeypatch.setitem(sys.modules, "ntop", ntop)
    monkeypatch.setitem(sys.modules, "ntop.core", ntop.core)
    phase = read_implicit(path)
    assert phase.bounds == (-0.01, 0.01, -0.02, 0.02, -0.03, 0.03)
    np.testing.assert_allclose(phase.field(0, 0, 0), -0.005)
    x = np.array([[0], [0.003]])
    y = np.array([0, 0.004])
    np.testing.assert_allclose(phase.field(x, y, 0), np.hypot(x, y) - 0.005)
    assert phase.surface_mesh(resolution=30).n_cells > 0


@pytest.mark.skipif(
    "NTOP_IMPLICIT_FIXTURE" not in os.environ, reason="requires nTop Core and a body"
)
def test_ntop_native_file():
    import ntop.core as ntc

    path = Path(os.environ["NTOP_IMPLICIT_FIXTURE"])
    phase = read_implicit(path)
    body = ntc.load(str(path))
    lo, hi = body.bounding_box.min, body.bounding_box.max
    points = np.linspace(lo, hi, 11)
    np.testing.assert_allclose(phase.field(*points.T), body.field(points))
    np.testing.assert_allclose(
        np.reshape(phase.bounds, (3, 2)), np.column_stack((lo, hi))
    )


@pytest.mark.parametrize("suffix", [".vdb", ".nvdb"])
def test_export_sphere_distances_and_world_coordinates(tmp_path, suffix):
    vdb = pytest.importorskip("openvdb")
    if suffix == ".nvdb":
        nano = pytest.importorskip("nanovdb")
    center = np.array([3.125, -4.25, 1.375])
    bounds = tuple(np.column_stack((center - 1.4, center + 1.4)).ravel())
    phase = Phase(
        field=lambda x, y, z: (
            (x - center[0]) ** 2 + (y - center[1]) ** 2 + (z - center[2]) ** 2
        ),
        iso=1,
        bounds=bounds,
        name="sphere",
        resolution=41,
    )
    path = tmp_path / ("sphere" + suffix)
    write_vdb(phase, path, voxel_size=0.1)
    if suffix == ".nvdb":
        handle = nano.io.readGrid(str(path))
        assert nano.tools.validateGrids(handle, nano.CheckMode.Full, False)
        grid = nano.tools.nanoToOpenVDB(handle)
    else:
        grid = vdb.read(str(path), "sphere")
    assert grid.gridClass == vdb.GridClass.LEVEL_SET
    assert grid.background == pytest.approx(0.3)
    assert grid.transform.voxelSize() == pytest.approx([0.1] * 3)
    # Check values through the upstream accessor independently of read_vdb.
    for r in (0.85, 1.0, 1.15):
        ijk = grid.transform.worldToIndexCellCentered(tuple(center + [r, 0, 0]))
        xyz = grid.transform.indexToWorld(ijk)
        expected = np.linalg.norm(xyz - center) - 1.0
        assert grid.getConstAccessor().getValue(ijk) == pytest.approx(
            expected, abs=0.008
        )

    imported = read_vdb(path)
    assert imported.name == "sphere"
    r = np.array([0, 0.85, 1, 1.15, 3])
    np.testing.assert_allclose(
        imported.field(center[0] + r, center[1], center[2]),
        np.clip(r - 1, -0.3, 0.3),
        atol=0.008,
    )


def test_read_transformed_fog_grid_and_select_name(tmp_path):
    vdb = pytest.importorskip("openvdb")
    density = vdb.FloatGrid()
    density.name = "density"
    density.gridClass = vdb.GridClass.FOG_VOLUME
    density.transform = vdb.createLinearTransform(
        [[0, 0.5, 0, 0], [-1, 0, 0, 0], [0.25, 0, 2, 0], [7, -13, 2, 1]]
    )
    density.copyFromArray(
        np.array([1, 3], dtype=np.float32).reshape(2, 1, 1), ijk=(-9, 3, 4)
    )
    unused = vdb.FloatGrid()
    unused.name = "other"
    path = tmp_path / "multi.vdb"
    vdb.write(str(path), [unused, density])
    with pytest.raises(ValueError, match="grid_name"):
        read_vdb(path, iso=1.5)
    with pytest.raises(ValueError, match="Specify iso"):
        read_vdb(path, grid_name="density")
    phase = read_vdb(path, grid_name="density", iso=1.5)
    xyz = density.transform.indexToWorld((-8.5, 3, 4))
    assert phase.field(*xyz) == pytest.approx(-2)
    assert phase.field(*xyz) < phase.iso < phase.field(0, 0, 0)


def test_bounded_field_and_open_mesh(tmp_path):
    pytest.importorskip("openvdb")
    import pyvista as pv

    # The half-space fills the bbox to the left of x=0.2.
    phase = Phase(field=lambda x, y, z: x, iso=0.2, bounds=(-1, 1) * 3)
    path = tmp_path / "bounded.vdb"
    write_vdb(phase, path, voxel_size=0.1, resolution=18)
    imported = read_vdb(path)
    np.testing.assert_allclose(
        imported.field(np.array([-1.1, -0.9, 0.1, 0.3]), 0, 0),
        [0.1, -0.1, -0.1, 0.1],
        atol=0.01,
    )
    initial = path.read_bytes()
    with pytest.raises(ValueError, match="closed"):
        write_vdb(Phase.from_mesh(pv.Plane()), path, voxel_size=0.1)
    assert path.read_bytes() == initial


def test_bounded_gyroid_sheet(tmp_path):
    pytest.importorskip("openvdb")
    phase = Phase.from_shape(
        Tpms(surface_function=surface_functions.gyroid, offset=0.3), resolution=45
    )
    path = tmp_path / "gyroid.vdb"
    write_vdb(phase, path, voxel_size=0.02)
    sheet = read_vdb(path)
    # Along y=z=0 the gyroid mid-surface passes through x=0 and x=0.5.
    assert sheet.field(0, 0, 0) < 0
    assert sheet.field(0.25, 0, 0) > 0
    assert sheet.field(0.55, 0, 0) > 0
