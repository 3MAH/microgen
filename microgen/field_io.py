"""Exchange field-backed phases with nTop, OpenVDB and NanoVDB."""

from __future__ import annotations

from itertools import product
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from scipy.ndimage import map_coordinates

from .phase import Phase, _bounds_from
from .shape import Shape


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


def _is_nanovdb(path: Path) -> bool:
    suffix = path.suffix.lower()
    if suffix not in {".vdb", ".nvdb"}:
        raise ValueError("Expected a .vdb or .nvdb file")
    return suffix == ".nvdb"


def _select_grid(names: list[str], name: str | None) -> str:
    if name is None and len(names) == 1:
        return names[0]
    if name is None or names.count(name) != 1:
        raise ValueError(f"Select a unique grid_name from {names!r}")
    return name


def read_vdb(
    path: str | Path,
    *,
    grid_name: str | None = None,
    iso: float | None = None,
    resolution: int = 50,
) -> Phase:
    """Read an affine scalar grid from OpenVDB or NanoVDB.

    Level sets default to the zero isosurface. Other float grids require a
    threshold. Values on the background side of the threshold are exterior.
    The returned field interpolates the eight neighbouring samples, including
    inactive tiles. Coordinates follow the grid's world transform. When the
    background is below the threshold, both field and threshold change sign
    to preserve the phase convention that smaller values are inside.
    """
    import openvdb as vdb

    path = Path(path)
    if _is_nanovdb(path):
        import nanovdb as nano

        names = [entry.gridName for entry in nano.io.readGridMetaData(str(path))]
        name = _select_grid(names, grid_name)
        handle = nano.io.readGrid(str(path), names.index(name))
        grid = nano.tools.nanoToOpenVDB(handle)
    else:
        names = [entry.name for entry in vdb.readAllGridMetadata(str(path))]
        name = _select_grid(names, grid_name)
        grid = vdb.read(str(path), name)

    if grid.valueTypeName not in {"float", "double"} or not grid.transform.isLinear:
        raise ValueError(
            "Expected a floating-point scalar grid with an affine transform"
        )
    if grid.empty():
        raise ValueError("Cannot derive phase bounds from an empty grid")
    if iso is None:
        if grid.gridClass != vdb.GridClass.LEVEL_SET:
            raise ValueError("Specify iso for a grid other than a level set")
        iso = 0.0
    background = grid.background
    if not np.isfinite([iso, background]).all() or iso == background:
        raise ValueError("iso and background must be finite and distinct")
    sign = 1 if background > iso else -1

    # Include one exterior sample around the active box for interpolation.
    lo, hi = np.array(grid.evalActiveVoxelBoundingBox(), dtype=np.int64)
    lo, hi = lo - 1, hi + 1
    to_world = grid.transform.indexToWorld
    corners = np.array([to_world(p) for p in product(*zip(lo.tolist(), hi.tolist()))])
    origin = np.array(to_world((0, 0, 0)))
    edges = np.array([to_world(axis) for axis in np.eye(3).tolist()]) - origin
    to_index = np.linalg.inv(edges)

    def field(x, y, z):
        points = np.stack(np.broadcast_arrays(x, y, z), axis=-1)
        indices = (points.reshape(-1, 3) - origin) @ to_index
        values = np.full(len(indices), background, dtype=np.float64)
        near = np.flatnonzero(((indices >= lo) & (indices <= hi)).all(axis=1))
        if near.size:
            # Sample only the touched 8³ blocks, even when separate bodies
            # make the active bounding box much larger than the sparse tree.
            blocks = np.floor(indices[near] / 8).astype(np.int64)
            order = np.lexsort(blocks.T)
            boundaries = np.flatnonzero(np.any(np.diff(blocks[order], axis=0), axis=1))
            samples = np.empty((9, 9, 9), dtype=np.float64)
            for group in np.split(order, boundaries + 1):
                start = blocks[group[0]] * 8
                grid.copyToArray(samples, ijk=start.tolist())
                rows = near[group]
                values[rows] = map_coordinates(
                    samples, (indices[rows] - start).T, order=1, mode="nearest"
                )
        return sign * values.reshape(points.shape[:-1])

    return Phase(
        field=field,
        bounds=_bounds_from(corners.min(axis=0), corners.max(axis=0)),
        iso=sign * iso,
        name=name,
        resolution=resolution,
    )


def write_vdb(
    phase: Phase,
    path: str | Path,
    *,
    voxel_size: float,
    resolution: int | None = None,
) -> None:
    """Write a float32 narrow-band level set to an OpenVDB or NanoVDB file.

    For a field-backed phase, resolution controls sampling of the bounded
    source solid. For a mesh-backed phase the source surface must be closed.
    voxel_size sets the output pitch in world units. The grid stores signed
    distances within three voxels of the surface.
    """
    import openvdb as vdb

    path = Path(path)
    nano_format = _is_nanovdb(path)
    if nano_format:
        import nanovdb as nano
    if not np.isfinite(voxel_size) or voxel_size <= 0:
        raise ValueError("voxel_size must be finite and positive")
    if phase.field is None:
        mesh = phase.surface_mesh()
    else:
        # Shape's outside halo closes periodic solids at the phase bounds.
        field, iso = phase.field, phase.iso
        resolution = phase.resolution if resolution is None else resolution
        if resolution < 2:
            raise ValueError("Field sampling requires at least two points per axis")
        shape = Shape(field=lambda x, y, z: field(x, y, z) - iso, bounds=phase.bounds)
        mesh = shape.generate_surface_mesh(resolution=resolution)
    # Contouring can leave zero-area cells on a cap as line segments.
    mesh = mesh.triangulate()
    faces = mesh.faces.reshape(-1, 4)
    if not len(faces) or mesh.n_open_edges:
        raise ValueError("A nonempty, closed triangular surface is required")

    # The mesher accepts float32 vertices. Subtract the origin in float64
    # first so large world translations do not consume the mesh precision.
    points = np.asarray(mesh.points, dtype=np.float64)
    if phase.field is not None:
        # Project the halo's cap vertices back to the specified domain.
        lo, hi = np.asarray(phase.bounds).reshape(3, 2).T
        points = np.clip(points, lo, hi)
    origin = points.min(axis=0)
    grid = vdb.FloatGrid.createLevelSetFromPolygons(
        np.ascontiguousarray(points - origin, dtype=np.float32),
        triangles=np.ascontiguousarray(faces[:, 1:], dtype=np.uint32),
        transform=vdb.createLinearTransform(voxelSize=voxel_size),
    )
    if grid.empty():
        raise ValueError("The surface produced an empty grid at this voxel_size")
    transform = grid.transform
    transform.postTranslate(tuple(origin))
    grid.transform = transform
    grid.name = phase.name

    # A failed export must leave any existing destination intact.
    with NamedTemporaryFile(dir=path.parent, suffix=path.suffix, delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        if nano_format:
            nano.io.writeGrid(str(temporary), nano.tools.openToNanoVDB(grid))
        else:
            vdb.write(str(temporary), grid)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
