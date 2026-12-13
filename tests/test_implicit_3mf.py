from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
import pytest

from microgen import Tpms, surface_functions
from microgen.implicit_3mf import write_gyroid_3mf


def _evaluate_graph(function, points):
    """Evaluate the scalar operations as serialized, independent of the writer."""
    ports = {"inputs.pos": points}
    operations = {
        "sin": np.sin,
        "cos": np.cos,
        "abs": np.abs,
        "sqrt": np.sqrt,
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


def test_gyroid_serialized_field_and_pose(tmp_path):
    mf = pytest.importorskip("lib3mf")
    g = Tpms(
        surface_function=surface_functions.gyroid,
        cell_size=(2, 3, 4),
        repeat_cell=(1, 2, 1),
        phase_shift=(0.2, 0.13, -0.4),
        offset=0.3,
        center=(3, 4, 5),
        orientation=(20, 15, 8),
    )
    path = tmp_path / "gyroid.3mf"
    write_gyroid_3mf(g, path, unit="millimeter")
    model = mf.get_wrapper().CreateModel()
    reader = model.QueryReader("3mf")
    reader.SetStrictModeActive(True)
    reader.ReadFromFile(str(path))
    assert reader.GetWarningCount() == 0
    with ZipFile(path) as archive:
        root = ET.fromstring(archive.read("3D/3dmodel.model"))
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
    expected = g.as_sheet().field(*world.T)
    actual = _evaluate_graph(root.find(".//{*}implicitfunction"), local)
    # lib3mf serializes implicit constant nodes with six significant digits.
    np.testing.assert_allclose(actual, expected, rtol=2e-4, atol=8e-6)
    np.testing.assert_array_equal(actual < 0, expected < 0)


def test_density_offset_is_not_a_constant_thickness(tmp_path):
    pytest.importorskip("lib3mf")
    gyroid = Tpms(surface_function=surface_functions.gyroid, density=1.0, resolution=8)
    gyroid._compute_offset_to_fit_density("sheet")
    with pytest.raises(ValueError, match="density"):
        write_gyroid_3mf(gyroid, tmp_path / "density.3mf", unit="meter")
