import numpy as np
import pytest

from microgen import Phase
from microgen.slicing import slice_contours, slice_mask, write_cli


def area(ring):
    return 0.5 * np.sum(ring[:-1, 0] * ring[1:, 1] - ring[1:, 0] * ring[:-1, 1])


def test_ring_contours_and_device_pixels():
    p = Phase(
        field=lambda x, y, z: abs(np.hypot(x, y) - 1.5),
        iso=0.5,
        bounds=(-2, 2, -2, 2, 0, 1),
    )
    rings = slice_contours(p, z=0.25, pitch=0.04)
    assert all(np.array_equal(r[0], r[-1]) for r in rings)
    assert sorted(map(area, rings)) == pytest.approx([-np.pi, 4 * np.pi], abs=0.004)
    mask = slice_mask(p, x=[0, 1.5, 2.1], y=[1.5, 0], z=0.25)
    np.testing.assert_array_equal(mask, [[True, False, False], [False, True, False]])
    assert not slice_mask(p, x=[1.5], y=[0], z=-0.1).any()


def test_cli_sphere_layers_and_units(tmp_path):
    p = Phase(
        field=lambda x, y, z: x * x + y * y + z * z,
        iso=1,
        bounds=(-1.1, 1.1, -1.1, 1.1, -1, 1),
    )
    path = tmp_path / "sphere.cli"
    write_cli(p, path, pitch=0.025, layer_height=0.6, mm_per_unit=1000)
    lines = path.read_text().splitlines()
    assert "$$VERSION/200" in lines and "$$GEOMETRYEND" == lines[-1]
    assert (
        float(next(s.split("/")[1] for s in lines if s.startswith("$$UNITS"))) == 1000
    )
    tops = [float(s.split("/")[1]) for s in lines if s.startswith("$$LAYER/")]
    assert tops == pytest.approx([-1, -0.4, 0.2, 0.8, 1])
    rings = [s.split("/")[1].split(",") for s in lines if s.startswith("$$POLYLINE")]
    for (lo, hi), (part, direction, n, *coords) in zip(
        zip(tops, tops[1:]), rings, strict=True
    ):
        assert (part, direction) == ("1", "1")
        ring = np.array(coords, float).reshape(int(n), 2)
        assert np.array_equal(ring[0], ring[-1])
        assert area(ring) == pytest.approx(
            np.pi * (1 - ((lo + hi) / 2) ** 2), abs=0.002
        )


def test_bounded_half_space_and_plateau():
    p = Phase(field=lambda x, y, z: x, bounds=(-1, 1, -2, 2, 0, 1))
    [ring] = slice_contours(p, z=0.5, pitch=0.2)
    assert area(ring) == pytest.approx(4)
    zero = Phase(field=lambda x, y, z: 0.0, bounds=p.bounds)
    assert slice_contours(zero, z=0.5, pitch=0.2) == []


def test_cli_roundoff_does_not_repeat_last_layer(tmp_path):
    phase = Phase(field=lambda x, y, z: x, bounds=(-1, 1, -1, 1, 0, 0.33))
    path = tmp_path / "layers.cli"
    write_cli(phase, path, pitch=0.25, layer_height=0.03, mm_per_unit=1)
    lines = path.read_text().splitlines()
    heights = [float(s.split("/")[1]) for s in lines if s.startswith("$$LAYER/")]
    assert heights == pytest.approx(np.arange(12) * 0.03)
    assert sum(s.startswith("$$POLYLINE/") for s in lines) == 11
