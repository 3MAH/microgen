"""Sample one XY layer of an implicit solid, or write a Common Layer Interface file."""

from pathlib import Path

import numpy as np

from ._output import temporary_output
from .phase import Phase


def _plane(phase, x, y, z):
    if phase.field is None:
        raise ValueError("Slicing requires a field-backed phase")
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if (
        x.ndim != 1
        or y.ndim != 1
        or not np.isfinite(z)
        or not np.isfinite(x).all()
        or not np.isfinite(y).all()
    ):
        raise ValueError(
            "Expected finite XY coordinate vectors and a finite layer height"
        )
    xmin, xmax, ymin, ymax, zmin, zmax = phase.bounds
    result = np.full((len(y), len(x)), np.inf)
    if zmin <= z <= zmax:
        cols = np.flatnonzero((x >= xmin) & (x <= xmax))
        rows = np.flatnonzero((y >= ymin) & (y <= ymax))
        if cols.size and rows.size:
            xx, yy = np.meshgrid(x[cols], y[rows])
            samples = phase.field(xx, yy, np.full_like(xx, z))
            if not np.isfinite(samples).all():
                raise ValueError(
                    "Implicit field returned a nonfinite value on the layer"
                )
            result[np.ix_(rows, cols)] = samples
    return result


def slice_mask(phase: Phase, *, x, y, z: float) -> np.ndarray:
    """Return a boolean mask at the supplied pixel centres, indexed [row_y, column_x].

    The caller sets the physical coordinates and row direction of its device.
    A sample belongs to the solid when it is within bounds and field < iso.
    """
    return _plane(phase, x, y, z) < phase.iso


def slice_contours(phase: Phase, *, z: float, pitch: float) -> list[np.ndarray]:
    """Return closed XY rings at z. Outer boundaries run anticlockwise, holes clockwise.

    Marching squares interpolates the sampled field. The grid includes both
    ends of each phase bound and has spacing at most pitch in world units.
    """
    from contourpy import contour_generator

    if phase.field is None or not np.isfinite(z):
        raise ValueError("Expected a field-backed phase and finite height")
    if not np.isfinite(pitch) or pitch <= 0:
        raise ValueError("pitch must be finite and positive")
    xmin, xmax, ymin, ymax, zmin, zmax = phase.bounds
    if not zmin <= z <= zmax:
        return []
    x, y = (
        np.linspace(a, b, int(np.ceil((b - a) / pitch)) + 1)
        for a, b in ((xmin, xmax), (ymin, ymax))
    )
    values = _plane(phase, x, y, z)
    generator = contour_generator(x=x, y=y, z=values, fill_type="OuterOffset")
    polygons, offsets = generator.filled(
        -np.inf, np.nextafter(float(phase.iso), -np.inf)
    )
    rings = []
    for polygon, breaks in zip(polygons, offsets, strict=True):
        for start, end in zip(breaks[:-1], breaks[1:], strict=True):
            ring = polygon[start:end]
            # At exact grid-node crossings marching squares can emit a
            # zero-area loop. Such a loop has no printable cross-section.
            if _signed_area(ring) != 0:
                rings.append(ring)
    return rings


def _signed_area(ring):
    x, y = (ring - ring[0]).T
    return 0.5 * (x[:-1] @ y[1:] - y[:-1] @ x[1:])


def _cli_real(value):
    # CLI 2.0 requires a decimal point, at most 16 digits and no exponent.
    integer_digits = len(str(int(abs(value))))
    result = np.format_float_positional(
        value,
        precision=max(0, 16 - integer_digits),
        unique=False,
        fractional=True,
        trim=".",
    )
    if len(result.lstrip("-").replace(".", "")) > 16:
        raise ValueError(
            f"{value} exceeds CLI real-number precision in the chosen units"
        )
    return result


def write_cli(
    phase: Phase,
    path: str | Path,
    *,
    pitch: float,
    layer_height: float,
    mm_per_unit: float,
) -> None:
    """Write ASCII CLI 2.0 contours, preserving the phase's world coordinates.

    pitch and layer_height use phase units. mm_per_unit declares their scale
    in millimetres. Each layer samples its midpoint and records its upper Z.
    The final layer ends at the phase's upper bound.
    """
    if phase.field is None or not all(
        np.isfinite(v) and v > 0 for v in (pitch, layer_height, mm_per_unit)
    ):
        raise ValueError(
            "A field-backed phase and positive finite pitches and unit scale are required"
        )
    zmin, zmax = phase.bounds[-2:]
    units = _cli_real(mm_per_unit)
    if float(units) == 0:
        raise ValueError("mm_per_unit rounds to zero at CLI precision")
    with temporary_output(path) as temporary:
        with temporary.open("w", encoding="ascii", newline="\r\n") as out:
            out.write(
                f'$$HEADERSTART\n$$ASCII\n$$UNITS/{units}\n$$VERSION/200\n$$LABEL/1,"part"\n$$HEADEREND\n$$GEOMETRYSTART\n'
            )
            out.write(f"$$LAYER/{_cli_real(zmin)}\n")
            bottom = zmin
            last_height = _cli_real(zmin)
            for i in range(1, int(np.ceil((zmax - zmin) / layer_height)) + 1):
                top = min(zmin + i * layer_height, zmax)
                # Distinct floating-point endpoints can serialize to the same layer.
                height = _cli_real(top)
                if float(height) <= float(last_height):
                    continue
                last_height = height
                out.write(f"$$LAYER/{height}\n")
                for ring in slice_contours(phase, z=(bottom + top) / 2, pitch=pitch):
                    coords = ",".join(_cli_real(v) for v in ring.flat)
                    direction = int(_signed_area(ring) > 0)
                    out.write(f"$$POLYLINE/1,{direction},{len(ring)},{coords}\n")
                bottom = top
            out.write("$$GEOMETRYEND\n")
