"""
Open-cell Voronoi foam
======================

Place one seed in each of 176 subdivisions. Increase ``jitter`` from zero
to one to move from a rectangular grid to a random position within each
subdivision. Keep the seed fixed to compare strut radii and junction blends.

Run with ``--interactive`` to adjust the sliders. Press **N** for a new
layout and **Enter** to export the current settings at full resolution.
Without that flag the example writes the STL immediately. Use ``--output``
to choose another file and ``--periodic`` to wrap all three axes.
"""

from argparse import ArgumentParser
from functools import partial
from pathlib import Path

import pyvista as pv

from microgen import VoronoiFoam

PARAMETERS = dict(
    dim=(30, 12, 10),
    cell_counts=(11, 4, 4),
    strut_radius=0.2,
    jitter=0.75,
    blend=0.42,
    seed=42,
)

# %%
# The default box has struts along the pore rims on its faces. Set
# ``periodic=(True, True, False)`` to wrap only the x and y directions.
if pv.BUILDING_GALLERY:
    foam = VoronoiFoam(**PARAMETERS)
    mesh = foam.generate_surface_mesh(resolution=288)
    mesh.plot(color="#a6bac9", smooth_shading=True)


# %%
# Rebuild the preview when a slider is released. Use the finer default
# resolution for the exported surface.
def export(parameters, path):
    """Use the full sampling resolution for export."""
    mesh = VoronoiFoam(**parameters).generate_surface_mesh()
    mesh.save(path)
    print(f"Saved {path.as_posix()} with {parameters}")


def preview(path, *, periodic=False):
    """Rebuild a coarse preview on slider release and keep the camera pose."""
    parameters = PARAMETERS.copy()
    parameters["periodic"] = periodic
    plotter = pv.Plotter(window_size=(1280, 800), title="Microgen | Voronoi foam")
    plotter.set_background("#eff3f6")
    plotter.camera_position = [(43, -52, 20), (1.5, 0, 0), (0, 0, 1)]
    plotter.camera.view_angle = 24

    def refresh():
        plotter.remove_actor("saved", render=False)
        mesh = VoronoiFoam(**parameters).generate_surface_mesh(resolution=240)
        plotter.add_mesh(
            mesh,
            name="foam",
            reset_camera=False,
            color="#a6bac9",
            smooth_shading=True,
            specular=0.3,
            show_scalar_bar=False,
        )
        plotter.reset_camera_clipping_range()
        plotter.add_text(
            f"Seed {parameters['seed']}     N   New layout     Enter   Save STL",
            position="upper_left",
            font_size=12,
            color="#1e4057",
            name="status",
        )

    def update(key, value):
        if parameters[key] != value:
            parameters[key] = round(value, 2)
            refresh()

    def save():
        export(parameters, path)
        plotter.add_text(
            f"Saved {path.name}",
            position="upper_right",
            font_size=12,
            color="#12635e",
            name="saved",
        )

    for i, (key, title, limits) in enumerate(
        (
            ("strut_radius", "Strut radius", (0.15, 0.4)),
            ("jitter", "Jitter", (0, 1)),
            ("blend", "Junction blend", (0, 0.65)),
        )
    ):
        x = i / 3
        plotter.add_slider_widget(
            partial(update, key),
            limits,
            value=parameters[key],
            title=title,
            pointa=(x + 0.04, 0.08),
            pointb=(x + 0.29, 0.08),
            color="#1e4057",
            fmt="%.2f",
            interaction_event="end",
        )
    plotter.add_key_event("n", lambda: update("seed", parameters["seed"] + 1))
    plotter.add_key_event("Return", save)
    refresh()
    return plotter


if __name__ == "__main__" and not pv.BUILDING_GALLERY:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--interactive", action="store_true")
    parser.add_argument("--periodic", action="store_true", help="Wrap all three axes")
    parser.add_argument(
        "--output", type=Path, default=Path(__file__).with_suffix(".stl")
    )
    args = parser.parse_args()
    if args.interactive:
        preview(args.output, periodic=args.periodic).show()
    else:
        export({**PARAMETERS, "periodic": args.periodic}, args.output)
