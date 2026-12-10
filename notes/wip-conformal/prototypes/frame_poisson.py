"""Conformal gyroid in the bunny by a least-squares frame-aligned map.

1. w: signed distance on a regular grid, n = grad(w smoothed over SIGMA).
2. Target frame: at each point, the smallest rotation R taking the lattice
   axis closest to +-n onto +-n.  It does not depend on the sign of n, so it
   is continuous across the medial axis of thin parts.
3. Map q(p) minimizing |grad q - R^T|^2 over the box: three Poisson problems
   with Neumann conditions, solved by a DCT.
4. Field gyroid(2 pi q / L), clipped by the bunny.

Where R is integrable the cells are exact cubes with a face on the skin; the
least squares spread the rest (curvature, changes of closest axis).
"""

from __future__ import annotations

import sys
import time

import numpy as np
import pyvista as pv
from scipy.fft import dctn, idctn
from scipy.ndimage import gaussian_filter

from microgen.shape.surface_functions import gyroid

PI = np.pi
L, LEVEL = 0.6, 0.4


def target_frame(w, h, sigma, fade=None):
    """Columns R e_i of the smallest rotation taking the closest axis to n; (3, 3, ...)."""
    ws = gaussian_filter(w, sigma / h) if sigma > 0 else w
    n = np.stack(np.gradient(ws, h))
    n /= np.maximum(np.linalg.norm(n, axis=0), 1e-12)
    k = np.abs(n).argmax(axis=0)
    s = np.sign(np.take_along_axis(n, k[None], 0)[0])
    s[s == 0] = 1.0
    m = n * s  # closest axis is +e_k
    a = np.zeros_like(n)
    np.put_along_axis(a, k[None], 1.0, 0)
    v = np.cross(a, m, axis=0)
    sin = np.linalg.norm(v, axis=0)
    theta = np.arctan2(sin, (a * m).sum(axis=0))
    if fade is not None:  # full snap below fade[0], none above fade[1] (radians)
        t = np.clip((theta - fade[0]) / (fade[1] - fade[0]), 0, 1)
        theta = theta * (1 - t**3 * (10 - 15 * t + 6 * t * t))
    axis = v / np.maximum(sin, 1e-12)
    cols = []
    for i in range(3):
        e = np.zeros_like(n)
        e[i] = 1.0
        cols.append(e * np.cos(theta) + np.cross(axis, e, axis=0) * np.sin(theta) + axis * axis[i] * (1 - np.cos(theta)))
    return np.stack(cols), n  # cols[i] = R e_i = target grad q_i


def solve_map(target, h):
    """q_i minimizing |D q_i - target_i|^2 (forward differences, Neumann), by DCT."""
    shape = target.shape[2:]
    eig = np.zeros(shape)
    for ax, size in enumerate(shape):
        lam = (2.0 - 2.0 * np.cos(PI * np.arange(size) / size)) / h**2
        eig += lam.reshape([-1 if j == ax else 1 for j in range(3)])
    eig[0, 0, 0] = 1.0
    q = []
    for i in range(3):
        rhs = np.zeros(shape)
        for ax in range(3):
            t = np.moveaxis(target[i, ax], ax, 0)
            edge = 0.5 * (t[1:] + t[:-1]) / h
            r = np.moveaxis(rhs, ax, 0)
            r[1:] += edge
            r[:-1] -= edge
        hat = dctn(rhs, type=2) / eig
        hat[0, 0, 0] = 0.0
        q.append(idctn(hat, type=2))
    return np.stack(q)


def report(q, n, w, h, name):
    J = np.stack([np.stack(np.gradient(q[i], h), -1) for i in range(3)], -2)  # (..., i, ax)
    inside = w < -2 * h
    for label, mask in (("skin (depth < L)", inside & (w > -L)), ("all inside", inside)):
        idx = np.flatnonzero(mask)
        sel = np.random.default_rng(0).choice(idx, 100000)
        Js = J.reshape(-1, 3, 3)[sel]
        sv = np.linalg.svd(Js, compute_uv=False)
        size = 1.0 / sv
        ns = n.reshape(3, -1)[:, sel].T
        # lattice direction of the skin normal: J^-T n ~ which q-axis the layers follow
        g = np.linalg.solve(np.swapaxes(Js, 1, 2), ns[..., None])[..., 0]
        g /= np.linalg.norm(g, axis=1)[:, None]
        align = np.degrees(np.arccos(np.clip(np.abs(g).max(axis=1), 0, 1)))
        det = np.linalg.det(Js)
        vol = np.abs(det) ** (-1 / 3)
        print(f"    mean cell size (det^-1/3) quantiles 5/50/95%: {np.quantile(vol, .05):.2f} {np.median(vol):.2f} {np.quantile(vol, .95):.2f}; "
              f"largest size quantiles 50/95/99%: {np.median(size[:, 2]):.2f} {np.quantile(size[:, 2], .95):.2f} {np.quantile(size[:, 2], .99):.2f}")
        print(
            f"  {name} {label}: size/L 5%-95% {np.quantile(size[:, 0], .05):.2f}-{np.quantile(size[:, 2], .95):.2f}, "
            f"aspect median {np.median(size[:, 0] / size[:, 2]):.2f} (5% {np.quantile(size[:, 0] / size[:, 2], .05):.2f}), "
            f"normal/axis angle median {np.median(align):.0f} deg (95% {np.quantile(align, .95):.0f}), folds {np.mean(det <= 0):.1e}"
        )


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    g = pv.read("bunny_distance.vti")
    dims, h = g.dimensions, g.spacing[0]
    w = g["implicit_distance"].reshape(dims, order="F")
    p = g.points.T.reshape((3, *dims), order="F")
    for name, sigma in (("cartesian", None), ("frame_s05", 0.5 * L), ("frame_s10", 1.0 * L)):
        t0 = time.time()
        if sigma is None:
            q = p.copy()
            n = target_frame(w, h, 0.5 * L)[1]
        else:
            target, n = target_frame(w, h, sigma)
            q = solve_map(target, h)
            q += (p - q).mean(axis=(1, 2, 3), keepdims=True)
        print(f"{name}: map in {time.time() - t0:.1f} s")
        report(q, n, w, h, name)
        if sigma is None:
            continue
        f = np.maximum(np.abs(gyroid(*(2 * PI * q / L))) - LEVEL, 4.0 * w)
        g["f"] = f.ravel(order="F")
        m = g.contour([0.0], scalars="f").triangulate().clean()
        c = np.unique(m.connectivity()["RegionId"], return_counts=True)[1]
        print(f"  {m.n_cells} triangles, {len(c)} pieces (largest {c.max()})")
        m.save(f"{out}/bunny_{name}.vtk")
