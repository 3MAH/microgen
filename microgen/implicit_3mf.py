"""Write bounded analytic or sampled fields using the 3MF Volumetric Extension."""

from dataclasses import dataclass
from functools import cache
from io import BytesIO
from itertools import count, product
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np

from ._output import temporary_output
from .phase import Phase
from .shape import Tpms, surface_functions
from .volume_io import _sample_field


@dataclass(frozen=True)
class _Expression:
    """A scalar node in one of Microgen's trigonometric surface equations."""

    kind: str
    args: tuple

    def __add__(self, other):
        return self if other == 0 else _Expression("Addition", (self, other))

    __radd__ = __add__

    def __sub__(self, other):
        return self if other == 0 else _Expression("Subtraction", (self, other))

    def __rsub__(self, other):
        return _Expression("Subtraction", (other, self))

    def __mul__(self, other):
        if other == 0:
            return 0
        return self if other == 1 else _Expression("Multiplication", (self, other))

    __rmul__ = __mul__

    def sin(self):
        return _Expression("Sin", (self,))

    def cos(self):
        return _Expression("Cos", (self,))


def _gradient(expr, axis):
    if not isinstance(expr, _Expression):
        return 0
    a = expr.args[0]
    if expr.kind == "angle":
        return int(a == axis)
    da = _gradient(a, axis)
    if expr.kind == "Sin":
        return a.cos() * da
    if expr.kind == "Cos":
        return a.sin() * (-1 * da)
    b = expr.args[1]
    db = _gradient(b, axis)
    if expr.kind == "Addition":
        return da + db
    if expr.kind == "Subtraction":
        return da - db
    if expr.kind == "Multiplication":
        return da * b + a * db
    raise ValueError(f"Unknown operation {expr.kind}")


_CORE = "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"
_VOLUME = "http://schemas.3mf.io/3dmanufacturing/volumetric/2022/01"
_IMPLICIT = "http://schemas.3mf.io/3dmanufacturing/implicit/2023/12"
_RELATIONSHIPS = "http://schemas.openxmlformats.org/package/2006/relationships"
_REL_TYPE = "http://schemas.microsoft.com/3dmanufacturing/2013/01/"
_UNITS = ("micrometer", "millimeter", "centimeter", "inch", "foot", "meter")


def _model(unit, *, analytic):
    if unit.lower() not in _UNITS:
        raise ValueError(f"Choose a 3MF length unit from {_UNITS}")
    model = ET.Element(
        "model",
        {
            "xmlns": _CORE,
            "xmlns:v": _VOLUME,
            "xml:lang": "en-US",
            "unit": unit.lower(),
            "requiredextensions": "v i" if analytic else "v",
        },
    )
    if analytic:
        model.set("xmlns:i", _IMPLICIT)
    return model, ET.SubElement(model, "resources")


def write_gyroid_3mf(
    gyroid: Tpms, path: str | Path, *, unit: str, thickness: float | None = None
) -> None:
    """Write a constant-thickness Cartesian gyroid sheet."""
    if (
        type(gyroid) is not Tpms
        or gyroid.surface_function is not surface_functions.gyroid
    ):
        raise ValueError("Expected a Cartesian Tpms using surface_functions.gyroid")
    write_tpms_3mf(gyroid, path, unit=unit, thickness=thickness)


def write_tpms_3mf(
    tpms: Tpms,
    path: str | Path,
    *,
    unit: str,
    type_part: str = "sheet",
    thickness: float | None = None,
) -> None:
    """Write a built-in Cartesian sheet or skeletal solid as an analytic level set.

    thickness overrides the sheet thickness in model units. Skeletal solids
    use the TPMS offset. Use write_field_3mf for a general bounded field.
    """

    surface = tpms.surface_function
    if (
        type(tpms) is not Tpms
        or getattr(surface_functions, getattr(surface, "__name__", ""), None)
        is not surface
        or getattr(surface, "__module__", None) != surface_functions.__name__
    ):
        raise ValueError(
            "Expected a built-in Cartesian TPMS. Use write_field_3mf for other fields"
        )
    if type_part not in ("sheet", "lower skeletal", "upper skeletal"):
        raise ValueError("Choose sheet, lower skeletal or upper skeletal")
    if thickness is not None and type_part != "sheet":
        raise ValueError("thickness overrides apply only to sheets")
    if thickness is None:
        if tpms.density is not None:
            raise ValueError(
                "For a density target, supply sheet thickness or use write_field_3mf"
            )
        if not np.isscalar(tpms.offset) or tpms._offset_func is not None:
            raise ValueError(
                "Expected a constant offset. Use write_field_3mf for a graded field"
            )
        thickness = tpms._frep_thickness(tpms.offset)
    if not np.isfinite(thickness) or (type_part == "sheet" and thickness <= 0):
        raise ValueError("Expected a finite offset and a positive sheet thickness")

    model, resources = _model(unit, analytic=True)
    fn = ET.SubElement(
        resources,
        "i:implicitfunction",
        id="1",
        displayname=f"{surface.__name__} {type_part}",
    )
    ET.SubElement(ET.SubElement(fn, "i:in"), "i:vector", identifier="pos")
    xyz = ET.SubElement(fn, "i:decomposevector", identifier="xyz")
    ET.SubElement(
        ET.SubElement(xyz, "i:in"), "i:vectorref", identifier="A", ref="inputs.pos"
    )
    outputs = ET.SubElement(xyz, "i:out")
    for axis in "xyz":
        ET.SubElement(outputs, "i:scalar", identifier=axis)
    sequence = count()

    @cache
    def constant(value):
        name = f"c{next(sequence)}"
        node = ET.SubElement(fn, "i:constant", identifier=name, value=str(float(value)))
        ET.SubElement(ET.SubElement(node, "i:out"), "i:scalar", identifier="value")
        return f"{name}.value"

    def op(kind, *sources):
        name = f"n{next(sequence)}"
        node = ET.SubElement(fn, "i:" + kind.lower(), identifier=name)
        inputs = ET.SubElement(node, "i:in")
        for key, source in zip("ABCD"[: len(sources)], sources, strict=True):
            ET.SubElement(inputs, "i:scalarref", identifier=key, ref=source)
        ET.SubElement(ET.SubElement(node, "i:out"), "i:scalar", identifier="result")
        return f"{name}.result"

    k = [constant(2 * np.pi / size) for size in tpms.cell_size]
    angles = [
        op("Multiplication", frequency, op("Addition", coord, constant(shift)))
        for coord, shift, frequency in zip(
            ("xyz.x", "xyz.y", "xyz.z"),
            tpms.phase_shift,
            k,
            strict=True,
        )
    ]

    @cache
    def emit(expr):
        if not isinstance(expr, _Expression):
            return constant(expr)
        if expr.kind == "angle":
            return angles[expr.args[0]]
        return op(expr.kind, *(emit(arg) for arg in expr.args))

    raw = surface(*(_Expression("angle", (i,)) for i in range(3)))
    squares = []
    for axis, frequency in enumerate(k):
        grad = op("Multiplication", frequency, emit(_gradient(raw, axis)))
        squares.append(op("Multiplication", grad, grad))
    squared_norm = op("Addition", op("Addition", squares[0], squares[1]), squares[2])
    norm = op("Pow", squared_norm, constant(0.5))
    denominator = op("Select", constant(1e-10), norm, norm, constant(1))
    value = op("Division", emit(raw), denominator)
    half_offset = constant(thickness / 2)
    if type_part == "sheet":
        value = op("Subtraction", op("Abs", value), half_offset)
    elif type_part == "lower skeletal":
        value = op("Addition", value, half_offset)
    else:
        value = op("Subtraction", half_offset, value)
    ET.SubElement(
        ET.SubElement(fn, "i:out"), "i:scalarref", identifier="distance", ref=value
    )

    half = 0.5 * tpms.cell_size * tpms.repeat_cell
    pose = np.vstack((tpms.orientation.as_matrix().T, tpms.center))
    _add_level(model, resources, "1", "distance", -half, half, pose=pose)
    with (
        temporary_output(path) as output,
        ZipFile(output, "w", ZIP_DEFLATED) as archive,
    ):
        _write_package(archive, model)


def write_field_3mf(
    phase: Phase, path: str | Path, *, dimensions: tuple[int, int, int], unit: str
) -> None:
    """Sample a bounded phase on an XYZ point grid and write a 16-bit image stack.

    The stored zero level matches phase.iso. Grid spacing and quantization
    limit fidelity. The reader linearly interpolates the samples.
    """
    from PIL import Image

    model, resources = _model(unit, analytic=False)
    values, lo, hi = _sample_field(phase, dimensions)
    values -= phase.iso
    if not np.isfinite(values).all():
        raise ValueError("Expected finite scalar samples and isovalue")
    peak = max(abs(values.min()), abs(values.max())) or 1.0
    nx, ny, nz = dimensions
    image = ET.SubElement(resources, "v:image3d", id="1", name="field")
    stack = ET.SubElement(
        image, "v:imagestack", columncount=str(nx), rowcount=str(ny), sheetcount=str(nz)
    )
    # Centre zero on an exactly representable code. The function's sign defines the solid.
    ET.SubElement(
        resources,
        "v:functionfromimage3d",
        id="2",
        image3did="1",
        valuescale="65535",
        valueoffset="-32768",
        filter="linear",
        tilestyleu="clamp",
        tilestylev="clamp",
        tilestylew="clamp",
    )
    dims = np.asarray(dimensions)
    scale = (1 - 1 / dims) / (hi - lo)
    transform = np.vstack((np.diag(scale), 0.5 / dims - lo * scale))
    _add_level(model, resources, "2", "red", lo, hi, transform=transform)
    sheets = []
    with (
        temporary_output(path) as output,
        ZipFile(output, "w", ZIP_DEFLATED) as archive,
    ):
        for k in range(nz):
            name = f"3D/volumetric/field/sheet{k}.png"
            sheets.append(name)
            ET.SubElement(stack, "v:imagesheet", path="/" + name)
            # The top PNG row is at high V. Sheets increase from low to high W.
            plane = values[:, ::-1, k].T / peak
            codes = (np.rint(32767 * plane) + 32768).astype(np.uint16)
            with BytesIO() as data:
                Image.fromarray(codes).save(data, format="PNG")
                archive.writestr(name, data.getvalue())
        _write_package(archive, model, sheets)


def _matrix(values):
    return " ".join(str(float(v)) for v in values.flat)


def _add_level(
    model, resources, function_id, channel, lo, hi, *, pose=None, transform=None
):
    # 3MF requires a closed mesh to declare a level set's evaluation domain.
    mesh = ET.SubElement(
        ET.SubElement(resources, "object", id="3", type="model"), "mesh"
    )
    vertices = ET.SubElement(mesh, "vertices")
    for p in product(*zip(lo, hi, strict=True)):
        ET.SubElement(vertices, "vertex", dict(zip("xyz", map(str, p), strict=True)))
    triangles = ET.SubElement(mesh, "triangles")
    faces = [
        (0, 1, 3),
        (0, 3, 2),
        (4, 6, 7),
        (4, 7, 5),
        (0, 4, 5),
        (0, 5, 1),
        (2, 3, 7),
        (2, 7, 6),
        (0, 2, 6),
        (0, 6, 4),
        (1, 5, 7),
        (1, 7, 3),
    ]
    for a, b, c in faces:
        ET.SubElement(triangles, "triangle", v1=str(a), v2=str(b), v3=str(c))
    solid = ET.SubElement(resources, "object", id="4", type="model")
    level = ET.SubElement(
        solid,
        "v:levelset",
        functionid=function_id,
        channel=channel,
        meshid="3",
        meshbboxonly="true",
    )
    if transform is not None:
        level.set("transform", _matrix(transform))
    item = ET.SubElement(ET.SubElement(model, "build"), "item", objectid="4")
    if pose is not None:
        item.set("transform", _matrix(pose))


def _write_package(archive, model, sheets=()):
    types = ET.Element(
        "Types", xmlns="http://schemas.openxmlformats.org/package/2006/content-types"
    )
    ET.SubElement(
        types,
        "Default",
        Extension="rels",
        ContentType="application/vnd.openxmlformats-package.relationships+xml",
    )
    ET.SubElement(
        types,
        "Default",
        Extension="model",
        ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml",
    )
    relationships = ET.Element("Relationships", xmlns=_RELATIONSHIPS)
    ET.SubElement(
        relationships,
        "Relationship",
        Id="model",
        Type=_REL_TYPE + "3dmodel",
        Target="/3D/3dmodel.model",
    )
    parts = {
        "3D/3dmodel.model": model,
        "_rels/.rels": relationships,
        "[Content_Types].xml": types,
    }
    if sheets:
        ET.SubElement(types, "Default", Extension="png", ContentType="image/png")
        textures = ET.Element("Relationships", xmlns=_RELATIONSHIPS)
        for i, sheet in enumerate(sheets):
            ET.SubElement(
                textures,
                "Relationship",
                Id=f"sheet{i}",
                Type=_REL_TYPE + "3dtexture",
                Target="/" + sheet,
            )
        parts["3D/_rels/3dmodel.model.rels"] = textures
    for name, element in parts.items():
        archive.writestr(
            name, ET.tostring(element, encoding="utf-8", xml_declaration=True)
        )
