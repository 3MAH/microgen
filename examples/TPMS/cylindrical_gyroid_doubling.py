"""
Cylindrical gyroid doubling its cells around the axis
=====================================================

On a cylinder, the arc length of a cell grows with the radius.  Here the
number of cells around the axis doubles across a ring, from 8 inside to 16
outside, so that the cells keep a size close to their radial period.

In the cylindrical parameters :math:`u = r - r_0`, :math:`v = n \\theta`,
:math:`w = z`, the inner field is the gyroid :math:`g(u, v, w)` and the outer
one is :math:`g(u, 2v, w)`.  In between, for :math:`|u| \\le \\pi/2`, a Fourier
series with harmonics up to 2, fitted by
:func:`~microgen.shape.surface_functions.fit_fourier_series`, matches each
gyroid and its :math:`u`-derivative on 5 x 5 nodes of its interface: the
field is :math:`C^1` on the two whole interfaces, with no seam, and the
remaining coefficients give the smoothest transition.

This field only defines the mid-surface :math:`f = 0` of the sheet.  Its
values are not distances: the gyroid is stretched by the polar map, and the
transition has no reason to keep :math:`|\\nabla f| = 1`, so a sheet
:math:`|f| \\le c` would be thicker where the field is flat.  The thickness is
therefore applied afterwards, as for the closed-form TPMS: the field is first
normalized to a signed distance :math:`f / |\\nabla f|` (first order) by
:func:`~microgen.shape.implicit_ops.normalize_to_sdf`, then
:func:`~microgen.shape.implicit_ops.shell` keeps the points within half the
thickness of the mid-surface.  The thickness is then a physical length, the
same in the gyroids and in the transition.
"""

import numpy as np

from microgen.shape.implicit_ops import (
    from_field,
    intersection,
    normalize_to_sdf,
    shell,
)
from microgen.shape.surface_functions import (
    fit_fourier_series,
    fourier_series,
    gyroid,
)

PI = np.pi
N_CELLS = 8  # cells around the axis on the inner side
R0 = 12.0  # radius of the middle of the transition
U_MAX = 2.5 * PI  # radial half-width of the ring
HEIGHT = 4 * PI
THICKNESS = 1.0


def inner(u, v, w):
    return gyroid(u, v, w)


def outer(u, v, w):
    return gyroid(u, 2 * v, w)


def d_inner(u, v, w):
    return np.cos(u) * np.cos(v) - np.sin(w) * np.sin(u)


def d_outer(u, v, w):
    return np.cos(u) * np.cos(2 * v) - np.sin(w) * np.sin(u)


nodes = 2 * PI * np.arange(5) / 5
vw = np.stack(np.meshgrid(nodes, nodes), -1).reshape(-1, 2)
low = np.column_stack([np.full(25, -0.5 * PI), vw])
high = np.column_stack([np.full(25, 0.5 * PI), vw])
transition = fourier_series(
    *fit_fourier_series(
        np.vstack([low, high]),
        np.concatenate([inner(*low.T), outer(*high.T)]),
        max_harmonic=2,
        derivatives=[(0, low, d_inner(*low.T)), (0, high, d_outer(*high.T))],
    )
)


def mid_surface(x, y, z):
    """Gyroid cells wrapped around z, with the transition in between."""
    u = np.hypot(x, y) - R0
    v = N_CELLS * np.arctan2(y, x)
    return np.where(
        u < -0.5 * PI,
        inner(u, v, z),
        np.where(u > 0.5 * PI, outer(u, v, z), transition(u, v, z)),
    )


r_out = R0 + U_MAX
bounds = (-r_out, r_out, -r_out, r_out, -0.5 * HEIGHT, 0.5 * HEIGHT)
sheet = shell(normalize_to_sdf(from_field(mid_surface, bounds)), THICKNESS)
ring = from_field(lambda x, y, z: np.abs(np.hypot(x, y) - R0) - U_MAX, bounds)
mesh = intersection(sheet, ring).generate_surface_mesh(resolution=120)

# %%
mesh.plot(smooth_shading=True, color="#ef7d2d")
