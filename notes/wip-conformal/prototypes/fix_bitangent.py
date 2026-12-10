import sys, numpy as np
from itertools import product
from microgen.shape.implicit_ops import from_field
from microgen.shape.surface_functions import fit_fourier_series, fourier_series, gyroid
PI = np.pi
def derivative(fit, axis):
    return fourier_series(fit.modes, fit.amplitudes * fit.modes[:, axis], fit.phases + 0.5 * PI)
def build(variant):
    H = 2 if variant.startswith('h2') else 1
    morph_value = -0.5 * 3**0.5 if variant.endswith('neg') else None
    corners = np.array(list(product([-1.0, 1.0], repeat=3)))
    heights = -PI + PI * np.arange(1, 9) / 12
    angle, height = np.meshgrid(np.linspace(-PI, PI, 16, endpoint=False), np.concatenate([heights, -heights]))
    ring = 0.5 * np.column_stack([np.cos(angle).ravel(), np.sin(angle).ravel()])
    h = height.ravel()
    tubes = np.vstack([np.column_stack([ring[:, 0], ring[:, 1], h]), np.column_stack([ring[:, 0], h, ring[:, 1]]), np.column_stack([h, ring[:, 0], ring[:, 1]])])
    pts = [np.zeros((1, 3)), corners, tubes]; vals = [[-0.5 * 3**0.5], np.full(8, 0.5 * 2**0.5), np.zeros(len(tubes))]
    if "axes" in variant:  # axis points of the three struts, value = -(tube radius) like a distance
        hh = np.concatenate([heights, -heights])
        ax = np.vstack([np.column_stack([0 * hh, 0 * hh, hh]), np.column_stack([0 * hh, hh, 0 * hh]), np.column_stack([hh, 0 * hh, 0 * hh])])
        pts.append(ax); vals.append(np.full(len(ax), -0.5))
    if variant.startswith("rep"):
        k = int(variant[3:]); pts.append(np.zeros((k, 3))); vals.append(np.full(k, -0.5 * 3**0.5))
    P, V = np.vstack(pts), np.concatenate(vals)
    strut_fit = fit_fourier_series(P, V, max_harmonic=H)
    nodes = 2 * PI * np.arange(5) / 5
    samples = np.stack(np.meshgrid(nodes, nodes, nodes), -1).reshape(-1, 3)
    sheet_fit = fit_fourier_series(samples, gyroid(*samples.T) ** 2 - 0.25, max_harmonic=2)
    strut, sheet = fourier_series(*strut_fit), fourier_series(*sheet_fit)
    xy = np.stack(np.meshgrid(nodes, nodes), -1).reshape(-1, 2)
    low = np.column_stack([xy, np.full(25, -0.5 * PI)]); high = np.column_stack([xy, np.full(25, 0.5 * PI)])
    o = np.zeros((1, 3))
    morph = fourier_series(*fit_fourier_series(np.vstack([low, high, o]), np.concatenate([sheet(*low.T), strut(*high.T), strut(*o.T) if morph_value is None else [morph_value]]), max_harmonic=2,
        derivatives=[(2, low, derivative(sheet_fit, 2)(*low.T)), (2, high, derivative(strut_fit, 2)(*high.T))]))
    field = lambda x, y, z: np.where(z < -0.5 * PI, sheet(x, y, z), np.where(z > 0.5 * PI, strut(x, y, z), morph(x, y, z)))
    z = np.linspace(-PI / 2, PI / 2, 9)
    print(f"{variant}: strut(0)={strut(*o.T)[0]:+.3f}, tube residual max {np.abs(strut(*tubes.T)).max():.3f}, corners {strut(*corners.T).mean():.3f}, "
          f"axis z=pi: {strut(np.zeros(1), np.zeros(1), np.full(1, PI))[0]:+.3f}, morph on axis: {np.round(morph(0 * z, 0 * z, z), 2)}")
    m = from_field(field, bounds=(-3 * PI, 3 * PI) * 3).generate_surface_mesh(resolution=120)
    n = np.unique(m.connectivity()["RegionId"], return_counts=True)[1]
    print(f"   {m.n_cells} triangles, pieces {sorted(n.tolist(), reverse=True)[:12]}, manifold {m.is_manifold}")
    m.save(f"bitangent_{variant}.vtk")
for v in sys.argv[1:]:
    build(v)
