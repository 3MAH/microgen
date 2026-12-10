"""Gyroid shell with locally oriented cells and a nearly constant cell size.

Thick spherical shell 2 <= r <= 5, radial cell size L = 1.

Orientation: a continuous tangent frame on a sphere always has a singular
point (hairy ball), so one chart cannot do it.  The shell is covered by the
6 charts of the equiangular cube-sphere: on the face of normal sigma e_i,
alpha = atan(p_j / sigma p_i), beta = atan(p_k / sigma p_i), each in
[-pi/4, pi/4], with (e_j, e_k, sigma e_i) right-handed so that the chirality
of the gyroid is the same on every face.  The cells are tangent to the
sphere, with no pole, and their size varies by less than 1.3 over a face.
The 6 fields are blended by a partition of unity over a strip around the cube
edges (half a cell wide).

Size: the tangential size of a cell grows like r; the number of cells per face
edge doubles across r = 3.5 (4 inside, 8 outside), with a C1 Hermite
transition fitted by fit_fourier_series on the coordinate surfaces
u = +-pi/2, u = 2 pi (r - 3.5) / L.

Variants:
* conformal: the removed Conformal class (commit 20201a9): radial = signed
  distance, tangential = global y and z, no chart, cells not oriented;
* cube6: cube-sphere, 6 cells per face edge everywhere;
* cube_bands: cube-sphere, 4 then 8 cells per face edge.
"""

from __future__ import annotations

import sys
import time

import numpy as np
import pyvista as pv

from microgen.shape.surface_functions import fit_fourier_series, fourier_series

PI = np.pi
R_IN, R_OUT, R_EDGE, L = 2.0, 5.0, 3.5, 1.0
LEVEL = 0.4
DELTA = 0.3  # chart blend strip, in tan units

G_MODES = np.array([(1, 1, 0), (1, -1, 0), (0, 1, 1), (0, 1, -1), (1, 0, 1), (-1, 0, 1)])
G_AMP, G_PHASE = np.full(6, 0.5), np.full(6, -0.5 * PI)


def series(modes):
    return fourier_series(modes, G_AMP, G_PHASE)


def d_series(modes, axis):
    return fourier_series(modes, G_AMP * modes[:, axis], G_PHASE + 0.5 * PI)


gyroid = series(G_MODES)
DOUBLED = G_MODES * np.array([2, 2, 1])  # gyroid(2a, 2b, u)


def hermite_morph():
    nodes = 2 * PI * np.arange(5) / 5
    ab = np.stack(np.meshgrid(nodes, nodes), -1).reshape(-1, 2)
    low = np.column_stack([ab, np.full(25, -0.5 * PI)])
    high = np.column_stack([ab, np.full(25, 0.5 * PI)])
    fit = fit_fourier_series(
        np.vstack([low, high]),
        np.concatenate([gyroid(*low.T), series(DOUBLED)(*high.T)]),
        max_harmonic=2,
        derivatives=[(2, low, d_series(G_MODES, 2)(*low.T)), (2, high, d_series(DOUBLED, 2)(*high.T))],
    )
    return fourier_series(*fit)


MORPH = hermite_morph()

# face: (normal axis i, sign, tangent axes j, k) with e_j x e_k = sign e_i
FACES = [(0, 1, 1, 2), (0, -1, 2, 1), (1, 1, 2, 0), (1, -1, 0, 2), (2, 1, 0, 1), (2, -1, 1, 0)]


def smoothstep(t):
    t = np.clip(t, 0.0, 1.0)
    return t**3 * (10 - 15 * t + 6 * t * t)


def face_field(p, r, face, kind):
    i, sign, j, k = face
    alpha = np.arctan(p[:, j] / (sign * p[:, i]))
    beta = np.arctan(p[:, k] / (sign * p[:, i]))
    u = 2 * PI * (r - R_EDGE) / L
    if kind == "cube6":
        return gyroid(24 * alpha, 24 * beta, u)  # 4 n alpha, n = 6
    if kind == "cube_glued":
        # -g(x + pi/2, ...) on 3 faces glues 8 of the 12 edges exactly (gluing2.py);
        # the 4 edges parallel to x stay broken
        if (i, sign) in SHIFTED:
            return -gyroid(24 * alpha + 0.5 * PI, 24 * beta + 0.5 * PI, u + 0.5 * PI)
        return gyroid(24 * alpha, 24 * beta, u)
    a, b = 16 * alpha, 16 * beta  # n = 4
    f = np.where(u < 0, gyroid(a, b, u), series(DOUBLED)(a, b, u))
    m = np.abs(u) <= 0.5 * PI
    f[m] = MORPH(a[m], b[m], u[m])
    return f


SHIFTED = {(0, -1), (1, 1), (2, 1)}
C_WARP = (PI / 4) ** 0.5  # radial size L / C, tangential pi L / (4 C)
P_NORM = 6.0


def cube_space(p, r, kind):
    """Map the spherical shell to nested cubes (or superballs) of half-size C r."""
    if kind == "superball":
        d = p / r[:, None]
        return C_WARP * p / (np.abs(d) ** P_NORM).sum(axis=1)[:, None] ** (1 / P_NORM)
    q = np.empty_like(p)
    face = np.abs(p).argmax(axis=1)
    for i, sign, j, k in FACES:
        m = (face == i) & (sign * p[:, i] > 0)
        s = C_WARP * r[m]
        q[m, i] = sign * s
        q[m, j] = s * 4 / PI * np.arctan(p[m, j] / (sign * p[m, i]))
        q[m, k] = s * 4 / PI * np.arctan(p[m, k] / (sign * p[m, i]))
    return q


def field(p, kind):
    r = np.linalg.norm(p, axis=1)
    if kind in ("cubewarp", "superball"):
        f = gyroid(*(2 * PI * cube_space(p, r, kind).T / L))
    elif kind == "conformal":
        f = gyroid(*(2 * PI * np.column_stack([p[:, 1], p[:, 2], r - R_EDGE]).T / L))
    elif kind == "cube_glued":
        # dominant face (exact C0 on the 8 glued edges), blend only across the
        # 4 broken edges, between the y and z faces
        f = np.empty(len(p))
        dom = np.abs(p).argmax(axis=1)
        for face in FACES:
            m = (dom == face[0]) & (face[1] * p[:, face[0]] > 0)
            f[m] = face_field(p[m], r[m], face, kind)
        yz = np.abs(p[:, 1:]).max(axis=1)
        near = (dom != 0) & (np.abs(p[:, 1:]).min(axis=1) > (1 - DELTA) * yz)
        acc, tot = np.zeros(near.sum()), np.zeros(near.sum())
        for face in FACES[2:]:
            t = face[1] * p[near, face[0]] / yz[near]
            w = smoothstep((t - (1 - DELTA)) / DELTA)
            ok = w > 0
            idx = np.flatnonzero(near)[ok]
            acc[ok] += w[ok] * np.abs(face_field(p[idx], r[idx], face, kind))
            tot[ok] += w[ok]
        f[near] = acc / tot
    else:
        top = np.abs(p).max(axis=1)
        f = np.zeros(len(p))
        total = np.zeros(len(p))
        for face in FACES:
            t = face[1] * p[:, face[0]] / top
            w = smoothstep((t - (1 - DELTA)) / DELTA)
            m = w > 0
            # blend |f|: two sheets out of phase average to a thinner sheet,
            # where blending f would average to 0, i.e. a solid wall
            f[m] += w[m] * np.abs(face_field(p[m], r[m], face, kind))
            total[m] += w[m]
        f /= total
    shell = np.maximum(R_IN - r, r - R_OUT)
    return np.maximum(np.abs(f) - LEVEL, 4.0 * shell)


def mesh(kind, resolution):
    lim = R_OUT + 0.05
    xs = np.linspace(-lim, lim, resolution)
    h = xs[1] - xs[0]
    grid = pv.ImageData(dimensions=(resolution,) * 3, spacing=(h,) * 3, origin=(-lim,) * 3)
    pts = grid.points
    values = np.ones(len(pts))
    r = np.linalg.norm(pts, axis=1)
    inside = np.flatnonzero((r > R_IN - 3 * h) & (r < R_OUT + 3 * h))
    for chunk in np.array_split(inside, 40):
        values[chunk] = field(pts[chunk], kind)
    grid["f"] = values
    return grid.contour([0.0], scalars="f").triangulate().clean()


def check_c1():
    rng = np.random.default_rng(0)
    a, b = rng.uniform(-9, 9, (2, 4000))
    h = 1e-6
    for u0, modes in ((-0.5 * PI, G_MODES), (0.5 * PI, DOUBLED)):
        u = np.full_like(a, u0)
        d = (MORPH(a, b, u + h) - MORPH(a, b, u - h)) / (2 * h)
        print(
            f"  u={u0 / PI:+.1f}pi: value {np.abs(MORPH(a, b, u) - series(modes)(a, b, u)).max():.1e}, "
            f"d/du {np.abs(d - d_series(modes, 2)(a, b, u)).max():.1e}"
        )


def cell_sizes():
    """Tangential cell sizes (along alpha and beta) on the +x face, over L."""
    print("  r    n   centre   edge mid   corner   (cell size along alpha / L)")
    for r in (2.0, 3.0, 3.49, 3.51, 4.0, 5.0):
        n = 4 if r < R_EDGE else 8
        sizes = []
        for alpha, beta in ((0, 0), (PI / 4, 0), (PI / 4, PI / 4)):
            # |dp/dalpha| on the sphere of radius r, p = r q / |q|, q = (1, tan a, tan b)
            q = np.array([1, np.tan(alpha), np.tan(beta)])
            dq = np.array([0, 1 / np.cos(alpha) ** 2, 0])
            nq = np.linalg.norm(q)
            dp = r * (dq / nq - q * (q @ dq) / nq**3)
            sizes.append(np.linalg.norm(dp) * (PI / 2) / n / L)
        print(f"{r:5.2f}  {n}  " + "  ".join(f"{s:8.2f}" for s in sizes))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    res = int(sys.argv[2]) if len(sys.argv) > 2 else 260
    kinds = sys.argv[3:] or ["conformal", "cube6", "cube_bands"]
    check_c1()
    cell_sizes()
    for kind in kinds:
        t0 = time.time()
        m = mesh(kind, res)
        m.save(f"{out}/cubesphere_{kind}.vtk")
        n = np.unique(m.connectivity()["RegionId"], return_counts=True)[1]
        print(f"{kind}: {m.n_cells} triangles, {len(n)} pieces (largest {n.max()}, next {np.sort(n)[-2] if len(n) > 1 else 0}), {time.time() - t0:.1f} s")
