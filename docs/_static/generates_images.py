import os.path

import pyvista as pv


def show_example(
    filename,
    screenshot=False,
    color=None,
    show_edges=False,
    screen_name=None,
    cmap="coolwarm",
    rotate=False,
    zoom=None,
):
    if not os.path.exists(filename):
        print(filename + " not found")
        return

    mesh = pv.read(filename)
    plotter = pv.Plotter(off_screen=screenshot)
    if rotate:
        plotter.camera_position = "zy"
        plotter.camera.position = (-1, 0.5, 0.5)
        plotter.camera.focal_point = (mesh.center[0], mesh.center[1], mesh.center[2])

    if zoom:
        plotter.camera.zoom(zoom)

    plotter.add_mesh(mesh, show_edges=show_edges, color=color, cmap=cmap)
    try:
        plotter.remove_scalar_bar()
    except Exception:
        pass

    if screenshot:
        if screen_name is None:
            screen_name = filename.split("/")[-1].split(".")[0] + ".png"
        screen_name = "examples/" + screen_name
        if os.path.exists(screen_name):
            print(screen_name + " already exists")
        plotter.screenshot(screen_name, transparent_background=True)
    else:
        plotter.show()
        print(plotter.camera.position)


def show_gyroid_grains(filename):
    """Draw the shared mesh with a distinct color for each grain."""
    if not os.path.exists(filename):
        print(filename + " not found")
        return
    skin = pv.read(filename).extract_surface(algorithm="dataset_surface")
    # Spread consecutive site IDs across the color scale.
    skin.cell_data["region"] = (skin.cell_data["grain_id"] * 37 + 7) % 101
    plotter = pv.Plotter(off_screen=True, window_size=(1520, 1250))
    plotter.set_background("#f6f8fa")
    plotter.enable_anti_aliasing("ssaa")
    plotter.add_mesh(
        skin,
        scalars="region",
        cmap="viridis",
        show_edges=True,
        line_width=0.8,
        edge_opacity=0.48,
        edge_color="#102238",
        show_scalar_bar=False,
        ambient=0.35,
        diffuse=0.67,
    )
    plotter.camera_position = [(1.95, 2.25, 1.77), (0.5, 0.5, 0.5), (0, 0, 1)]
    plotter.camera.parallel_projection = True
    plotter.camera.parallel_scale = 0.86
    plotter.show(screenshot="examples/Gyroid-voro.png")


example_path = "../../examples/"
show_example(filename=example_path + "BasicShapes/shapes/shapes.stl", screenshot=True)
show_example(filename=example_path + "BasicShapes/platon/platon.stl", screenshot=True)
show_example(
    filename=example_path + "Lattices/honeycomb/honeycomb.stl", screenshot=True
)
show_example(
    filename=example_path + "Lattices/octetTruss/octettruss.stl", screenshot=True
)
show_example(filename=example_path + "TPMS/tpmsShell/tpms_shell.stl", screenshot=True)
show_example(
    filename=example_path + "TPMS/tpmsSphere/tpms_sphere.stl",
    screenshot=True,
    # zoom=0.2
)
show_example(filename=example_path + "TPMS/gyroid/gyroid.stl", screenshot=True)
show_example(
    filename=example_path + "3Doperations/repeatGeom/repeated_geometry.stl",
    screenshot=True,
)
show_example(filename=example_path + "Lattices/lattices.stl", screenshot=True)
show_example(
    filename=example_path + "Lattices/auxetic_custom_lattice.stl", screenshot=True
)
show_example(
    filename=example_path + "3Doperations/rasterEllipsoid/rasterEllipsoid.vtk",
    screenshot=True,
    show_edges=True,
    rotate=True,
    zoom=0.75,
)
show_example(
    filename=example_path + "3Doperations/voronoi/Voronoi.vtk",
    screenshot=True,
    show_edges=False,
)
show_gyroid_grains(example_path + "3Doperations/voronoi_gyroid.vtu")
show_example(
    filename=example_path + "3Doperations/voronoi/Voronoi.vtk",
    screenshot=True,
    show_edges=True,
    screen_name="Mesh.png",
)
show_example(
    filename=example_path + "Lattices/octetTruss/octettruss.vtk",
    screenshot=True,
    show_edges=True,
    color="white",
    cmap=None,
    screen_name="mesh_periodic.png",
)
show_example(
    filename=example_path + "Mesh/mmg/finalmesh.vtk",
    screenshot=True,
    show_edges=True,
    color="white",
    cmap=None,
    screen_name="mmg.png",
)
show_example(
    filename=example_path + "Mesh/remesh/data/initial_gyroid_mesh.vtk",
    screenshot=True,
    show_edges=True,
    color="white",
    cmap=None,
    screen_name="initial_mesh.png",
)
show_example(
    filename=example_path + "Mesh/remesh/data/remeshed_gyroid_mesh.vtk",
    screenshot=True,
    show_edges=True,
    color="white",
    cmap=None,
    screen_name="remeshed_mesh.png",
)


# show_example(
#     filename=example_path + "TPMS/tpms/tpms.stl",
#     screenshot=False
# )


stl_files = [
    "BasicShapes/shapes/shapes.stl",
    "BasicShapes/platon/platon.stl",
    "Lattices/honeycomb/honeycomb.stl",
    "Lattices/octettruss/octettruss.stl",
    "TPMS/tpms_shell/tpms_shell.stl",
    "TPMS/tpms_sphere/tpms_sphere.stl",
    "TPMS/tpms/tpms.stl",
    "TPMS/gyroid/gyroid.stl",
    "3Doperations/repeatGeom/repeated_geometry.stl",
    "3Doperations/Voronoi/Voronoi.vtk",
    "3Doperations/voronoi_gyroid.vtu",
    # "3Doperations/rasterEllipsoid/rasterEllipsoid.vtk",
]
