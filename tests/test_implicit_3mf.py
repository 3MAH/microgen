from io import BytesIO
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
import pytest

from microgen import Phase, Tpms, surface_functions
from microgen.implicit_3mf import write_field_3mf, write_gyroid_3mf, write_tpms_3mf


def _evaluate_graph(function, points):
    """Evaluate the scalar operations as serialized, independent of the writer."""
    ports = {"inputs.pos": points}
    operations = {
        "sin": np.sin,
        "cos": np.cos,
        "abs": np.abs,
        "pow": np.power,
        "addition": np.add,
        "subtraction": np.subtract,
        "multiplication": np.multiply,
        "division": np.divide,
        "select": lambda a, b, c, d: np.where(a < b, c, d),
    }
    for node in function:
        kind = node.tag.split("}")[-1]
        if kind == "in":
            continue
        if kind == "out":
            return ports[node[0].attrib["ref"]]
        name = node.attrib["identifier"]
        if kind == "constant":
            ports[name + ".value"] = float(node.attrib["value"])
            continue
        # lib3mf may serialize the named ports in any order.
        inputs = sorted(node.find("{*}in"), key=lambda port: port.attrib["identifier"])
        args = [ports[port.attrib["ref"]] for port in inputs]
        if kind == "decomposevector":
            for axis, values in zip("xyz", args[0].T, strict=True):
                ports[f"{name}.{axis}"] = values
        else:
            ports[name + ".result"] = operations[kind](*args)
    raise AssertionError("Missing function output")


@pytest.mark.parametrize(
    "surface",
    [
        "gyroid",
        "schwarz_p",
        "schwarz_d",
        "neovius",
        "schoen_iwp",
        "schoen_frd",
        "fischer_koch_s",
        "pmy",
        "honeycomb",
        "lidinoid",
        "split_p",
        "honeycomb_gyroid",
        "honeycomb_schwarz_p",
        "honeycomb_schwarz_d",
        "honeycomb_schoen_iwp",
        "honeycomb_lidinoid",
    ],
)
@pytest.mark.parametrize("part", ["sheet", "lower skeletal", "upper skeletal"])
def test_serialized_field_and_pose(tmp_path, surface, part):
    g = Tpms(
        surface_function=getattr(surface_functions, surface),
        cell_size=(2, 3, 4),
        repeat_cell=(1, 2, 1),
        phase_shift=(0.2, 0.13, -0.4),
        offset=0.3,
        resolution=5,
        center=(3, 4, 5),
        orientation=(20, 15, 8),
    )
    path = tmp_path / "gyroid.3mf"
    if surface == "gyroid" and part == "sheet":
        write_gyroid_3mf(g, path, unit="millimeter")
    else:
        write_tpms_3mf(g, path, type_part=part, unit="millimeter")
    with ZipFile(path) as archive:
        root = ET.fromstring(archive.read("3D/3dmodel.model"))
    assert set(root.attrib["requiredextensions"].split()) == {"v", "i"}
    assert root.attrib["unit"] == "millimeter"
    level = root.find(".//{*}levelset")
    assert level.attrib["meshbboxonly"] == "true"
    assert len(root.findall(".//{*}triangle")) == 12
    vertices = np.array(
        [[float(e.attrib[k]) for k in "xyz"] for e in root.findall(".//{*}vertex")]
    )
    assert np.ptp(vertices, axis=0) == pytest.approx((2, 6, 4))
    local = np.random.default_rng(42).uniform(-1, 1, (200, 3))
    transform = np.fromstring(
        root.find(".//{*}item").attrib["transform"], sep=" "
    ).reshape(4, 3)
    world = local @ transform[:3] + transform[3]
    np.testing.assert_allclose(world, g.orientation.apply(local) + g.center, atol=2e-6)
    expected = getattr(g, "as_" + part.replace(" ", "_"))().field(*world.T)
    actual = _evaluate_graph(root.find(".//{*}implicitfunction"), local)
    np.testing.assert_allclose(actual, expected, rtol=2e-11, atol=2e-12)
    np.testing.assert_array_equal(actual < 0, expected < 0)


def test_native_reader(tmp_path):
    mf = pytest.importorskip("lib3mf")
    tpms = Tpms(surface_function=surface_functions.split_p, offset=0.1, resolution=5)
    path = tmp_path / "split.3mf"
    write_tpms_3mf(tpms, path, type_part="upper skeletal", unit="inch")
    model = mf.get_wrapper().CreateModel()
    reader = model.QueryReader("3mf")
    reader.SetStrictModeActive(True)
    reader.ReadFromFile(str(path))
    assert reader.GetWarningCount() == 0


def test_sampled_field_coordinates_and_iso(tmp_path):
    from PIL import Image
    from scipy.ndimage import map_coordinates

    def field(x, y, z):
        return 2 * x - y + 0.3 * z + 0.03 * x * y

    dims = np.array([9, 6, 8])
    lo = np.array([-1.0, 3.0, -4.0])
    hi = np.array([4.0, 9.0, 7.0])
    phase = Phase(field=field, iso=-0.75, bounds=tuple(np.column_stack((lo, hi)).flat))
    path = tmp_path / "volume.3mf"
    write_field_3mf(phase, path, dimensions=tuple(dims), unit="inch")
    with ZipFile(path) as archive:
        root = ET.fromstring(archive.read("3D/3dmodel.model"))
        assert root.attrib["unit"] == "inch"
        assert root.attrib["requiredextensions"] == "v"
        grid = root.find(".//{*}imagestack")
        assert [
            int(grid.attrib[k]) for k in ("columncount", "rowcount", "sheetcount")
        ] == list(dims)
        rels = ET.fromstring(archive.read("3D/_rels/3dmodel.model.rels"))
        paths = {
            r.attrib["Target"] for r in rels if r.attrib["Type"].endswith("/3dtexture")
        }
        planes = []
        for sheet in grid:
            part = sheet.attrib["path"]
            assert part in paths
            with Image.open(BytesIO(archive.read(part.lstrip("/")))) as image:
                assert image.size == tuple(dims[:2])
                planes.append(np.asarray(image).astype(float))
    data = np.stack(planes)
    fn = root.find(".//{*}functionfromimage3d")
    assert fn.attrib["filter"] == "linear"
    level = root.find(".//{*}levelset")
    assert level.attrib["functionid"] == fn.attrib["id"]
    assert level.attrib["channel"] == "red"
    assert level.attrib["meshbboxonly"] == "true"
    transform = np.fromstring(level.attrib["transform"], sep=" ").reshape(4, 3)
    coords = np.random.default_rng(42).uniform(lo, hi, size=(100, 3))
    points = np.vstack([coords, lo, hi])
    u, v, w = (points @ transform[:3] + transform[3]).T
    # Image stack axes are sheet, PNG row, PNG column.
    index = np.array([w * dims[2] - 0.5, (1 - v) * dims[1] - 0.5, u * dims[0] - 0.5])
    sample = map_coordinates(data, index, order=1, mode="nearest")
    decoded = sample / 65535 * float(fn.attrib["valuescale"]) + float(
        fn.attrib["valueoffset"]
    )
    original = field(*points.T) - phase.iso
    # A multilinear field interpolates exactly except for PNG quantization.
    corners = np.array(np.meshgrid(*zip(lo, hi, strict=True))).reshape(3, -1)
    peak = np.max(abs(field(*corners) - phase.iso))
    np.testing.assert_allclose(
        decoded * peak / 32767, original, atol=peak / (2 * 32767)
    )
    np.testing.assert_array_equal(decoded < 0, original < 0)


def test_native_rejects_unrepresentable_field(tmp_path):
    tpms = Tpms(surface_function=lambda x, y, z: x + y + z, resolution=5, offset=0.1)
    with pytest.raises(ValueError, match="write_field_3mf"):
        write_tpms_3mf(tpms, tmp_path / "custom.3mf", unit="meter")


def test_sampled_rejects_nonfinite_field(tmp_path):
    phase = Phase(field=lambda x, y, z: np.nan, bounds=(0, 1, 0, 1, 0, 1))
    path = tmp_path / "keep.3mf"
    path.write_bytes(b"existing")
    with pytest.raises(ValueError, match="finite"):
        write_field_3mf(phase, path, dimensions=(2, 2, 2), unit="meter")
    assert path.read_bytes() == b"existing"


def test_density_offset_is_not_a_constant_thickness(tmp_path):
    gyroid = Tpms(surface_function=surface_functions.gyroid, density=1.0, resolution=8)
    gyroid._compute_offset_to_fit_density("sheet")
    with pytest.raises(ValueError, match="density"):
        write_gyroid_3mf(gyroid, tmp_path / "density.3mf", unit="meter")
    with pytest.raises(ValueError, match="density"):
        write_tpms_3mf(
            gyroid, tmp_path / "solid.3mf", type_part="upper skeletal", unit="meter"
        )
    write_gyroid_3mf(gyroid, tmp_path / "sheet.3mf", thickness=0.1, unit="meter")
