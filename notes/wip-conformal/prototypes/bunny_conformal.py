"""Gyroid sheet inside the bunny: layers parallel to the skin, superball tangents.

w = signed distance to the bunny (< 0 inside), c = centre of mass,
d = (p - c) / |p - c|.

Variants:
* cartesian: g(2 pi p / L), clipped by the bunny (Infill);
* conformal: removed Conformal class: g(k p_y, k p_z, k w);
* hybrid: superball map with the radius replaced by R_REF + w,
      q = C (R_REF + w) d / ||d||_6,   field g(2 pi q / L);
  layers of q are level sets of w (parallel to the skin), the tangential
  coordinates come from the direction d as on the sphere.
"""

from __future__ import annotations

import sys
import time

import numpy as np
import pyvista as pv
from pyvista import examples

from microgen.shape.surface_functions import gyroid

PI = np.pi
L, LEVEL, P_NORM = 0.6, 0.4, 6.0
C_WARP = (PI / 4) ** 0.5

bunny = examples.download_bunny()
bunny.transform(np.diag([40.0, 40.0, 40.0, 1.0]), inplace=True)
bunny.translate(-np.array(bunny.center_of_mass()), inplace=True)
bunny = bunny.compute_normals(auto_orient_normals=True)
R_SURF = np.linalg.norm(bunny.points, axis=1)
R_REF = float(np.mean(R_SURF))


def grid(resolution):
    b = np.array(bunny.bounds).reshape(3, 2)
    b[:, 0] -= 0.1
    b[:, 1] += 0.1
    h = (b[:, 1] - b[:, 0]).max() / (resolution - 1)
    dims = np.ceil((b[:, 1] - b[:, 0]) / h).astype(int) + 1
    g = pv.ImageData(dimensions=dims, spacing=(h,) * 3, origin=b[:, 0])
    t = time.time()
    g = g.compute_implicit_distance(bunny)
    print(f"distance on {g.n_points} points: {time.time() - t:.0f} s, R_REF = {R_REF:.2f}, "
          f"surface radius {R_SURF.min():.2f}-{R_SURF.max():.2f}, depth max {-g['implicit_distance'].min():.2f}")
    return g


SKIN, CORE = 1.0 * L, 2.0 * L  # hybrid down to depth SKIN, Cartesian core below CORE
_tree = None


def skin_radius(p):
    """|p_s|, p_s the closest skin vertex: constant along the normal lines."""
    global _tree
    if _tree is None:
        from scipy.spatial import cKDTree
        _tree = cKDTree(bunny.points)
    return R_SURF[_tree.query(p, workers=-1)[1]]


def cube_q(p, w, kind="hybrid"):
    r = np.linalg.norm(p, axis=1)
    d = p / np.maximum(r, 1e-12)[:, None]
    if kind == "hybrid":
        rho = R_REF + w
    elif kind == "hybrid3":
        # projection on the skin along grad w: continuous away from the medial axis
        rho = np.linalg.norm(p - w[:, None] * GRAD_W, axis=1) + w
    else:
        rho = skin_radius(p) + w
    q = C_WARP * rho[:, None] * d / (np.abs(d) ** P_NORM).sum(axis=1)[:, None] ** (1 / P_NORM)
    if kind in ("hybrid2", "hybrid3"):
        t = np.clip((-w - SKIN) / (CORE - SKIN), 0, 1)
        s = (t**3 * (10 - 15 * t + 6 * t * t))[:, None]
        q = (1 - s) * q + s * C_WARP * p
    return q


def field(p, w, kind):
    k = 2 * PI / L
    if kind == "cartesian":
        return gyroid(*(k * p.T))
    if kind == "conformal":
        return gyroid(k * p[:, 1], k * p[:, 2], k * w)
    return gyroid(*(k * cube_q(p, w, kind).T))


def cell_stats(g, kind):
    """Physical cell sizes from the Jacobian of the gyroid arguments, inside the bunny."""
    p, w = g.points, g["implicit_distance"]
    k = 2 * PI / L
    if kind == "cartesian":
        args = k * p
    elif kind == "conformal":
        args = np.column_stack([k * p[:, 1], k * p[:, 2], k * w])
    else:
        args = k * cube_q(p, w, kind)
    dims = g.dimensions
    h = g.spacing[0]
    J = np.stack(
        [np.stack(np.gradient(a.reshape(dims, order="F"), h), -1).reshape(-1, 3, order="F") for a in args.T], 1
    )
    inside = np.flatnonzero(w < -2 * h)
    for name, part in (("skin (depth < 1 L)", inside[w[inside] > -L]), ("all", inside)):
        _stats(J, w, part, kind, name)


def _stats(J, w, inside, kind, name):
    sel = np.random.default_rng(0).choice(inside, 100000)
    sv = np.linalg.svd(J[sel], compute_uv=False)
    size = 2 * PI / sv / L  # cell sizes over L, descending sv -> ascending size
    aniso = size[:, 0] / size[:, 2]
    print(f"  {kind} {name}: size/L  5%-95%: {np.quantile(size[:, 0], .05):.2f}-{np.quantile(size[:, 2], .95):.2f}, "
          f"min/max aspect median {np.median(aniso):.2f}, 5% {np.quantile(aniso, .05):.2f}")


def mesh(g, kind):
    p, w = g.points, g["implicit_distance"]
    g["f"] = np.maximum(np.abs(field(p, w, kind)) - LEVEL, 4.0 * w)
    m = g.contour([0.0], scalars="f").triangulate().clean()
    n = np.unique(m.connectivity()["RegionId"], return_counts=True)[1]
    print(f"  {kind}: {m.n_cells} triangles, {len(n)} pieces (largest {n.max()})")
    return m


GRAD_W = None
if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    res = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    import os
    g = pv.read("bunny_distance.vti") if os.path.exists("bunny_distance.vti") else grid(res)
    g.save("bunny_distance.vti")
    GRAD_W = np.stack(np.gradient(g["implicit_distance"].reshape(g.dimensions, order="F"), g.spacing[0]), -1).reshape(-1, 3, order="F")
    for kind in sys.argv[3:] or ("cartesian", "conformal", "hybrid", "hybrid2"):
        cell_stats(g, kind)
        mesh(g, kind).save(f"{out}/bunny_{kind}.vtk")
