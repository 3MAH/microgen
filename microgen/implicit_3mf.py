"""Export an analytic gyroid sheet using the 3MF Volumetric Extension."""

from itertools import count, product
from pathlib import Path

import numpy as np

from ._output import temporary_output
from .shape import Tpms, surface_functions


def write_gyroid_3mf(
    gyroid: Tpms, path: str | Path, *, unit: str, thickness: float | None = None
) -> None:
    """Write the constant-thickness field of a Cartesian gyroid's as_sheet().

    unit names the length unit of the coordinates, e.g. "millimeter" or
    "meter". The 3MF build item carries the pose of the finite cell array.
    Requires the lib3mf Python bindings with volumetric support.
    """
    import lib3mf as mf

    if (
        type(gyroid) is not Tpms
        or gyroid.surface_function is not surface_functions.gyroid
    ):
        raise ValueError("Expected a Cartesian Tpms using surface_functions.gyroid")
    if thickness is None:
        if (
            gyroid.density is not None
            or not np.isscalar(gyroid.offset)
            or gyroid._offset_func is not None
        ):
            raise ValueError(
                "Supply a constant thickness for a graded or density-based gyroid"
            )
        thickness = gyroid._frep_thickness(gyroid.offset)
    if not np.isfinite(thickness) or thickness <= 0:
        raise ValueError("thickness must be finite and positive")
    units = {key.lower(): member for key, member in mf.ModelUnit.__members__.items()}
    if unit.lower() not in units:
        raise ValueError(f"Choose a 3MF length unit from {list(units)}")
    wrapper = mf.get_wrapper()
    model = wrapper.CreateModel()
    model.SetUnit(units[unit.lower()])
    fn = model.AddImplicitFunction()
    fn.SetIdentifier("gyroid_sheet")
    pos = fn.AddInput("pos", "", mf.ImplicitPortType.Vector)
    output = fn.AddOutput("distance", "", mf.ImplicitPortType.Scalar)
    sequence = count()

    def constant(value):
        node = fn.AddConstantNode(f"c{next(sequence)}", "", "")
        node.SetConstant(float(value))
        return node.GetOutputValue()

    def op(kind, *sources):
        node = fn.AddNode(
            getattr(mf.ImplicitNodeType, kind),
            f"{kind}{next(sequence)}",
            mf.ImplicitNodeConfiguration.ScalarToScalar,
            "",
            "",
        )
        for key, source in zip("ABCD"[: len(sources)], sources, strict=True):
            fn.AddLink(source, node.FindInput(key))
        return node.FindOutput("result")

    xyz = fn.AddDecomposeVectorNode("xyz", "", "")
    fn.AddLink(pos, xyz.GetInputA())
    k = [constant(2 * np.pi / size) for size in gyroid.cell_size]
    angles = [
        op("Multiplication", frequency, op("Addition", coord, constant(shift)))
        for coord, shift, frequency in zip(
            (xyz.GetOutputX(), xyz.GetOutputY(), xyz.GetOutputZ()),
            gyroid.phase_shift,
            k,
            strict=True,
        )
    ]
    sin = [op("Sinus", a) for a in angles]
    cos = [op("Cosinus", a) for a in angles]
    terms, squares = [], []
    for i in range(3):
        following, previous = (i + 1) % 3, (i - 1) % 3
        terms.append(op("Multiplication", sin[i], cos[following]))
        derivative = op(
            "Subtraction",
            op("Multiplication", cos[i], cos[following]),
            op("Multiplication", sin[previous], sin[i]),
        )
        gradient = op("Multiplication", k[i], derivative)
        squares.append(op("Multiplication", gradient, gradient))
    raw = op("Addition", op("Addition", terms[0], terms[1]), terms[2])
    norm = op(
        "Sqrt", op("Addition", op("Addition", squares[0], squares[1]), squares[2])
    )
    # Match normalize_to_sdf's fallback to the raw value at stationary points.
    denominator = op("Select", constant(1e-10), norm, norm, constant(1))
    sheet = op(
        "Subtraction",
        op("Abs", op("Division", raw, denominator)),
        constant(thickness / 2),
    )
    fn.AddLink(sheet, output)

    # 3MF requires a closed mesh to declare a level set's evaluation domain.
    # Only the bounding box is triangulated; its contents come from fn.
    half = 0.5 * gyroid.cell_size * gyroid.repeat_cell
    box = model.AddMeshObject()
    points = [
        mf.Position(tuple(sign * half))
        for sign in map(np.asarray, product((-1, 1), repeat=3))
    ]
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
    box.SetGeometry(points, [mf.Triangle(f) for f in faces])
    level = model.AddLevelSet()
    level.SetFunction(fn)
    level.SetChannelName("distance")
    level.SetMesh(box)
    level.SetMeshBBoxOnly(True)
    pose = wrapper.GetIdentityTransform()
    for i, row in enumerate(
        np.vstack((gyroid.orientation.as_matrix().T, gyroid.center))
    ):
        pose.Fields[i][:] = row
    model.AddBuildItem(level, pose)
    writer = model.QueryWriter("3mf")
    writer.SetDecimalPrecision(12)
    with temporary_output(path) as temporary:
        writer.WriteToFile(str(temporary))
