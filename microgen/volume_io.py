"""Import dense scalar volumes and save sampled phases as VTK ImageData."""

from itertools import product
from pathlib import Path

import numpy as np
import pyvista as pv
from scipy.ndimage import map_coordinates

from ._output import temporary_output
from .phase import Phase, _bounds_from


def _volume_phase(data, origin, directions, iso, above, name):
    data = np.asarray(data)
    if data.ndim != 3 or min(data.shape) < 2 or data.dtype.kind not in "biuf":
        raise ValueError(
            "Expected a 3D scalar volume with at least two samples per axis"
        )
    if not np.isfinite(iso) or not np.isfinite(data).all():
        raise ValueError("Expected finite scalar samples and isovalue")
    origin, edges = np.asarray(origin, dtype=float), np.asarray(directions, dtype=float)
    if (
        origin.shape != (3,)
        or edges.shape != (3, 3)
        or not np.isfinite(origin).all()
        or not np.isfinite(edges).all()
        or np.linalg.matrix_rank(edges) != 3
    ):
        raise ValueError(
            "Expected a finite origin and three independent space directions"
        )
    inverse = np.linalg.inv(edges)
    last = np.array(data.shape) - 1
    corners = origin + np.array(list(product(*[(0, n) for n in last]))) @ edges
    sign = -1 if above else 1

    def field(x, y, z):
        xyz = np.stack(np.broadcast_arrays(x, y, z), axis=-1)
        index = (xyz.reshape(-1, 3) - origin) @ inverse
        # Roundoff in an oblique transform can put an endpoint just outside.
        index = np.where(np.abs(index - np.rint(index)) < 1e-10, np.rint(index), index)
        values = map_coordinates(
            data, index.T, order=1, output=np.float64, mode="nearest"
        )
        outside = ((index < 0) | (index > last)).any(axis=1)
        values[outside] = iso + sign * max(1.0, abs(iso))
        return sign * values.reshape(xyz.shape[:-1])

    return Phase(
        field=field,
        iso=sign * iso,
        name=name,
        bounds=_bounds_from(corners.min(axis=0), corners.max(axis=0)),
    )


def read_nrrd(
    path: str | Path,
    *,
    iso: float | None = None,
    label: int | None = None,
    inside_above: bool = True,
) -> Phase:
    """Read a scalar NRRD in its declared spatial frame and length units.

    Select a density threshold or a single segmentation label. A label mask
    uses a half-voxel transition between adjacent samples. Requires pynrrd.
    """
    import nrrd

    if (iso is None) == (label is None):
        raise ValueError("Choose exactly one of iso and label")
    data, header = nrrd.read(str(path), index_order="F")
    directions = header.get("space directions")
    if directions is None:
        if "spacings" not in header:
            raise ValueError(
                "NRRD requires space directions or spacings for physical coordinates"
            )
        directions = np.diag(header["spacings"])
    if label is not None:
        data, iso, inside_above = data == label, 0.5, True
    return _volume_phase(
        data,
        header.get("space origin", (0, 0, 0)),
        directions,
        iso,
        inside_above,
        Path(path).stem,
    )


def read_vti(
    path: str | Path,
    *,
    scalars: str = "implicit",
    iso: float | None = None,
    inside_above: bool = False,
) -> Phase:
    """Read a point-sampled scalar VTK image, including its direction and extent."""
    image = pv.read(path)
    if not isinstance(image, pv.ImageData) or scalars not in image.point_data:
        raise ValueError(f"Expected VTK ImageData with point scalars {scalars!r}")
    values = np.asarray(image.point_data[scalars])
    if values.ndim != 1:
        raise ValueError("Expected one scalar per VTK image point")
    if iso is None:
        iso = (
            float(image.field_data["microgen_iso"][0])
            if "microgen_iso" in image.field_data
            else 0.0
        )
    edges = np.diag(image.spacing) @ image.direction_matrix.T
    origin = np.asarray(image.origin) + np.asarray(image.extent[::2]) @ edges
    return _volume_phase(
        values.reshape(image.dimensions, order="F"),
        origin,
        edges,
        iso,
        inside_above,
        Path(path).stem,
    )


def _sample_field(phase, dimensions):
    dims = np.asarray(dimensions)
    if dims.shape != (3,) or dims.dtype.kind not in "iu" or min(dims) < 2:
        raise ValueError("dimensions must contain three integers of at least two")
    if phase.field is None:
        raise ValueError("Expected a field-backed phase")
    lo, hi = np.asarray(phase.bounds).reshape(3, 2).T
    if not np.isfinite([lo, hi]).all() or np.any(hi <= lo):
        raise ValueError("Expected finite bounds with positive spans")
    x, y = np.meshgrid(
        *(np.linspace(lo[i], hi[i], dims[i]) for i in (0, 1)), indexing="ij"
    )
    values = np.empty(dimensions, dtype=np.float64, order="F")
    for k, z in enumerate(np.linspace(lo[2], hi[2], dims[2])):
        values[:, :, k] = phase.field(x, y, np.full_like(x, z))
    return values, lo, hi


def write_vti(
    phase: Phase, path: str | Path, *, dimensions: tuple[int, int, int]
) -> None:
    """Sample a bounded field at evenly spaced points along each world axis."""
    values, lo, hi = _sample_field(phase, dimensions)
    spacing = (hi - lo) / (np.asarray(dimensions) - 1)
    image = pv.ImageData(dimensions=dimensions, spacing=spacing, origin=lo)
    image.point_data["implicit"] = values.ravel(order="F")
    image.field_data["microgen_iso"] = [phase.iso]
    with temporary_output(path) as temporary:
        image.save(temporary)
