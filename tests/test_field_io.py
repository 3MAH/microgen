"""Check nTop implicit field import against analytic solids and native files."""

import os
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest

from microgen.field_io import read_implicit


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
