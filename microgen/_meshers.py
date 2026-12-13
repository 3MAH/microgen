"""Optional Meshers meshing and conversion to Microgen's VTK output."""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING

import numpy as np
import pyvista as pv

if TYPE_CHECKING:
    from scipy.spatial.transform import Rotation

    from microgen.shape._types import BoundsType, Field


def _load_meshers():
    """Load the optional backend only when requested."""
    try:
        return importlib.import_module("meshers")
    except ModuleNotFoundError as error:
        if error.name != "meshers":
            raise
        raise ImportError(
            "backend='meshers' requires the optional Meshers package. "
            "Install a tested Meshers wheel or microgen[meshers]."
        ) from error


def _geometry_options(bounds, options, length_scale=None):
    lengths = np.asarray(bounds, dtype=np.float64)
    lengths = lengths[1::2] - lengths[::2]
    mode = options.pop("geometry_tolerance_mode", "relative")
    if mode == "relative":
        scale = float(lengths.min()) if length_scale is None else length_scale
        options["geometry_tolerance"] = options.get("geometry_tolerance", 0.01) * scale
    elif mode != "absolute":
        raise ValueError(
            f"geometry_tolerance_mode must be 'relative' or 'absolute', not {mode!r}"
        )
    if "band" in options:
        raise ValueError(
            "The shape determines its solid region; band is not a meshing option"
        )
    return lengths


def _store_pairs(grid, periodic_pairs, shifts, rotation, center, transforms=None):
    for axis, pairs, shift in zip("xyz", periodic_pairs, shifts, strict=True):
        if len(pairs):
            grid.field_data[f"periodic_pairs_{axis}"] = pairs.copy()
            if transforms is None:
                transform = np.eye(4)
                transform[:3, 3] = shift
            else:
                placement = np.eye(4)
                if rotation is not None:
                    placement[:3, :3] = rotation.as_matrix()
                placement[:3, 3] = center
                transform = (
                    placement @ transforms["xyz".index(axis)] @ np.linalg.inv(placement)
                )
            grid.field_data[f"periodic_transform_{axis}"] = transform
            if np.allclose(transform[:3, :3], np.eye(3), atol=1e-12):
                grid.field_data[f"periodic_shift_{axis}"] = transform[:3, 3][
                    None, :
                ].copy()


def generate_surface(
    field,
    bounds: BoundsType,
    options: dict,
    *,
    rotation: Rotation | None = None,
    center=(0.0, 0.0, 0.0),
) -> pv.PolyData:
    """Extract Meshers triangles directly and restore their world coordinates."""
    options = dict(options)
    lengths = _geometry_options(bounds, options)
    reference = options.get("reference_points")
    if reference is not None:
        local = np.asarray(reference, dtype=float) - center
        options["reference_points"] = (
            rotation.inv().apply(local) if rotation is not None else local
        )
    native = _load_meshers().generate_surface(field, bounds=bounds, **options)
    if not len(native.triangles):
        return pv.PolyData()
    points, shifts = native.points, np.diag(lengths)
    if rotation is not None:
        points, shifts = rotation.apply(points), rotation.apply(shifts)
    surface = pv.PolyData.from_regular_faces(points + center, native.triangles)
    surface.cell_data["meshers_boundary_tags"] = native.boundary_tags
    for name in (
        "maximum_sampled_surface_error",
        "maximum_reference_error",
        "minimum_triangle_shape",
    ):
        value = native.diagnostics.get(name)
        if value is not None:
            surface.field_data[f"meshers_{name}"] = np.array([value])
    _store_pairs(surface, native.periodic_pairs, shifts, rotation, center)
    return surface


def generate_volume(
    field: Field,
    bounds: BoundsType | None,
    options: dict,
    *,
    default_cells=24,
    default_periodic: tuple[bool, bool, bool] = (False, False, False),
    length_scale: float | None = None,
    band=None,
    rotation: Rotation | None = None,
    center=(0.0, 0.0, 0.0),
    constraints=None,
    coordinate_map=None,
    periodic_transforms=None,
    weld_axis=None,
    adaptive_field=None,
    inverse_map=None,
) -> pv.UnstructuredGrid:
    """Mesh ``field < 0`` (or ``band``) on ``bounds`` with Meshers.

    Tet4/Tet10 output is converted to VTK, placed by ``rotation`` then
    ``center``, and keeps the boundary facets and periodic node pairs in
    ``field_data``.

    :param field: implicit field, negative inside
    :param bounds: ``(xmin, xmax, ymin, ymax, zmin, zmax)`` meshed by Meshers
    :param options: :func:`meshers.generate` options, plus
        ``geometry_tolerance_mode``: ``"relative"`` (default) multiplies
        ``geometry_tolerance`` (Meshers default ``0.01``) by ``length_scale``;
        ``"absolute"`` passes it unchanged, in length units
    :param default_cells: ``cells`` when the options do not set it
    :param default_periodic: ``periodic`` when the options do not set it
    :param length_scale: length of ``"relative"`` tolerances; defaults to
        the smallest extent of ``bounds``
    :param band: ``(lower, upper)``: mesh ``lower < field < upper`` instead
    :param rotation: rotation applied to the points and periodic shifts
    :param center: translation applied after ``rotation``
    :return: tetrahedral mesh
    :raises ImportError: if Meshers is not installed
    :raises ValueError: if ``bounds`` is ``None``, ``options`` holds ``band``
        or ``geometry_tolerance_mode`` is unknown
    """
    if bounds is None:
        raise ValueError("Bounds are required for Meshers volume meshing")
    options = dict(options)
    lengths = _geometry_options(bounds, options, length_scale)
    meshers = _load_meshers()

    if (
        constraints is not None
        and options.get("adapt", False)
        and adaptive_field is not None
    ):
        seeded = (
            getattr(meshers, "ADAPTIVE_MAPPED_INTERSECTIONS", False)
            and inverse_map is not None
            and options.get("order", 1) == 1
            and options.get("threads", 1) == 1
            and not options.get("curved_fit", False)
            and not options.get("interior_refine_nodes", 0)
            and not any(key in options for key in ("gradient", "size_field", "layers"))
        )
        if not seeded:
            field, field_bounds = adaptive_field
            return generate_volume(
                field,
                field_bounds,
                {**options, "geometry_tolerance_mode": "absolute"},
                default_cells=default_cells,
                rotation=rotation,
                center=center,
            )
    options.setdefault("cells", default_cells)
    options.setdefault("periodic", default_periodic)
    options.setdefault("threads", 1)
    options.setdefault("minimum_quality", 0.1)
    if constraints is None:
        native = meshers.generate(field, bounds=bounds, band=band, **options)
    else:
        if options.pop("order", 1) != 1 or options.pop("threads", 1) != 1:
            raise NotImplementedError(
                "Mapped and clipped TPMS currently require Tet4 and one thread"
            )
        adaptive = options.pop("adapt", False)
        if (adaptive and adaptive_field is None) or options.pop("curved_fit", False):
            raise NotImplementedError(
                "Mapped intersections do not support adaptive or quadratic fitting options"
            )
        options.setdefault("geometry_tolerance", 0.01)
        options.setdefault("max_tetrahedra", 250_000)
        if weld_axis is not None:
            options["closed_axes"] = tuple(axis == weld_axis for axis in range(3))
        if adaptive and adaptive_field is not None:
            options.pop("interior_refine_nodes", None)
            options.update(
                adapt=True, inverse_map=inverse_map, physical_bounds=adaptive_field[1]
            )
        native = meshers.generate_intersection(
            constraints,
            bounds=bounds,
            coordinate_map=coordinate_map,
            periodic_transforms=periodic_transforms,
            **options,
        )
    width = native.tetrahedra.shape[1]
    cell_type = {4: pv.CellType.TETRA, 10: pv.CellType.QUADRATIC_TETRA}[width]
    points, shifts = native.points, np.diag(lengths)
    if rotation is not None:
        points, shifts = rotation.apply(points), rotation.apply(shifts)
    points = points + np.asarray(center)
    grid = pv.UnstructuredGrid({cell_type: native.tetrahedra}, points)
    for key in ("threads", "evaluator", "defeaturing_moves"):
        if key in native.diagnostics:
            grid.field_data[f"meshers_{key}"] = np.asarray([native.diagnostics[key]])

    if native.parameters is not None:
        grid.point_data["meshers_parameters"] = native.parameters.copy()
    if native.constraint_masks is not None:
        grid.point_data["meshers_constraint_masks"] = native.constraint_masks.copy()
        grid.field_data["meshers_constraint_names"] = np.asarray(
            native.constraint_names
        )
        edges = native.feature_edges
        if len(edges):
            grid.field_data["meshers_feature_edges"] = np.unique(
                np.sort(edges, axis=1), axis=0
            )

    if len(native.surface):
        grid.field_data["meshers_boundary_faces"] = native.surface.copy()
        grid.field_data["meshers_boundary_tags"] = native.boundary_tags.copy()
    _store_pairs(
        grid,
        native.periodic_pairs,
        shifts,
        rotation,
        center,
        native.periodic_transforms,
    )
    return grid
