"""Variant: only the lattice axis closest to the normal is redirected.

Target gradients: grad q_k = +-n for the axis k closest to n (weight a), the
two others stay e_i:  grad q_i = e_i + a_i (s_i n - e_i).
Inside a region of constant k this target is integrable (n = grad w), so the
least-squares map is exact there: q_k = +-w + c, skin = lattice plane.
a_i = smoothstep((|n_i| - second largest |n_j|) / delta): 0 at ties.
"""
import sys, numpy as np, pyvista as pv
from scipy.ndimage import gaussian_filter
import frame_poisson as fp
from frame_poisson import LEVEL, PI, gyroid, report, solve_map


def target_shear(w, h, sigma, delta):
    n = np.stack(np.gradient(gaussian_filter(w, sigma / h), h))
    n /= np.maximum(np.linalg.norm(n, axis=0), 1e-12)
    an = np.abs(n)
    srt = np.sort(an, axis=0)
    target = np.zeros((3, 3, *w.shape))
    for i in range(3):
        if delta > 0:
            t = np.clip((an[i] - srt[1]) / delta, 0, 1)
            a = t**3 * (10 - 15 * t + 6 * t * t)
        else:
            a = (an[i] >= srt[2]).astype(float)
        target[i] = a * np.sign(n[i]) * n
        target[i, i] += 1 - a
    return target, n


def run(w, h, name, delta, g=None, wstat=None):
    target, n = target_shear(w, h, 0.5 * fp.L, delta)
    q = solve_map(target, h)
    report(q, n, w if wstat is None else wstat, h, name)
    if g is not None:
        g["f"] = np.maximum(np.abs(gyroid(*(2 * PI * q / fp.L))) - LEVEL, 4.0 * w).ravel(order="F")
        m = g.contour([0.0], scalars="f").triangulate().clean()
        c = np.unique(m.connectivity()["RegionId"], return_counts=True)[1]
        print(f"    {m.n_cells} triangles, {len(c)} pieces (largest {c.max()})")
        m.save(f"bunny_{name}.vtk")
    return q


if __name__ == "__main__":
    N = 220; lim = 5.3; xs = np.linspace(-lim, lim, N); h = xs[1] - xs[0]
    X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    r = np.sqrt(X**2 + Y**2 + Z**2)
    wshell = np.where((r > 2) & (r < 5), np.maximum(r - 5, 2 - r), 1.0)
    fp.L = 1.0
    for delta in (0.0, 0.2, 0.4):
        run(r - 5.0, h, f"sphere delta={delta}", delta, wstat=wshell)
    fp.L = 0.6
    g = pv.read("bunny_distance.vti"); dims, h = g.dimensions, g.spacing[0]
    w = g["implicit_distance"].reshape(dims, order="F")
    for delta in (0.0, 0.2, 0.4):
        run(w, h, f"shear_d{int(delta * 10)}", delta, g)
