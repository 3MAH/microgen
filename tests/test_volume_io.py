import numpy as np
import pytest

from microgen import Phase
from microgen.volume_io import read_nrrd, read_vti, write_vti


def test_vti_round_trip(tmp_path):
    p = Phase(
        field=lambda x, y, z: 2 * x - y + 3 * z, bounds=(-3, 4, 0, 2, 7, 9), iso=24
    )
    path = tmp_path / "field.vti"
    write_vti(p, path, dimensions=(4, 6, 8))
    result = read_vti(path)
    assert result.bounds == pytest.approx(p.bounds)
    assert result.iso == 24
    assert result.field(-0.2, 0.5, 8.2) == pytest.approx(p.field(-0.2, 0.5, 8.2))


def test_vti_nonzero_extent_and_orientation(tmp_path):
    import pyvista as pv

    image = pv.ImageData(dimensions=(3, 4, 5), spacing=(1, 2, 3), origin=(-5, 4, 9))
    image.extent = (-2, 0, 4, 7, 3, 7)
    image.direction_matrix = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    image["density"] = image.points @ [1, 2, 3]
    path = tmp_path / "placed.vti"
    image.save(path)
    p = read_vti(path, scalars="density", iso=40, inside_above=True)
    assert p.bounds == pytest.approx(image.bounds)
    assert p.field(*image.center) == pytest.approx(-np.dot(image.center, [1, 2, 3]))


@pytest.mark.parametrize("suffix", [".nrrd", ".nhdr"])
def test_nrrd_rotated_segmentation(tmp_path, suffix):
    nrrd = pytest.importorskip("nrrd")
    labels = np.zeros((3, 4, 5), np.uint8)
    labels[1, 2, 3] = 7
    origin = np.array([3, -5, 6])
    edges = np.array([[0, 2, 0], [-1, 0, 0], [0, 0, 0.5]])
    path = tmp_path / ("image" + suffix)
    nrrd.write(
        str(path),
        labels,
        header={
            "space": "right-anterior-superior",
            "space directions": edges,
            "space origin": origin,
        },
        index_order="F",
    )
    p = read_nrrd(path, label=7)
    assert p.field(*(origin + [1, 2, 3] @ edges)) < p.iso
    assert p.field(*origin) > p.iso
    q = read_nrrd(path, iso=3, inside_above=True)
    assert q.field(*(origin + [1, 2, 2.5] @ edges)) == pytest.approx(-3.5)
