"""Import nTop implicit bodies as field-backed phases."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .phase import Phase, _bounds_from


def read_implicit(path: str | Path, *, resolution: int = 50) -> Phase:
    """Load an nTop implicit body as a field-backed phase in metres.

    Requires the nTop Core Python package and native library. Field queries
    evaluate the loaded body directly, with no intermediate sampling grid.
    """
    import ntop.core as ntc

    body = ntc.load(str(path))
    bounds = _bounds_from(body.bounding_box.min, body.bounding_box.max)

    def field(x, y, z):
        points = np.stack(np.broadcast_arrays(x, y, z), axis=-1)
        batch = np.ascontiguousarray(points.reshape(-1, 3), dtype=np.float64)
        return body.field(batch).reshape(points.shape[:-1])

    return Phase(
        field=field, bounds=bounds, name=Path(path).stem, resolution=resolution
    )
