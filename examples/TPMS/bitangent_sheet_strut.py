"""
Bitangent transition from a gyroid sheet to struts
==================================================

A gyroid sheet below :math:`z = -\\pi/2` turns into a strut lattice above
:math:`z = \\pi/2`, with a field that is :math:`C^1` across both planes.
The construction follows the *bitangent surface* example of
`faitps <https://codeberg.org/okaleniuk/faitps>`_ by O. Kaleniuk (Ausheva N.,
Sydorenko Yu., Kaleniuk O., Van den Ecker P., Gerashchenko O., 2026,
*Strength of Materials and Theory of Structures*, 116, 120-132,
https://doi.org/10.32347/2410-2547.2026.116.120-132); every field is a truncated
Fourier series fitted by
:func:`~microgen.shape.surface_functions.fit_fourier_series`:

1. struts: least-squares fit (harmonics up to 1) of :math:`-\\sqrt{3}/2` at the
   cell centre, :math:`\\sqrt{2}/2` at the eight points
   :math:`(\\pm 1, \\pm 1, \\pm 1)` and 0 on three tubes of radius 0.5 along
   the axes.  The centre value weighs little against the tube points: the
   fitted field is slightly positive there, which leaves a small closed
   cavity at each node, as in faitps;
2. sheet: :math:`g^2 - 0.5^2`, with :math:`g` the gyroid.  It has the same
   surfaces :math:`|g| = 0.5` as :math:`|g| - 0.5`, but no kink: the square
   of the six gyroid modes only has harmonics up to 2, so the fit on the
   :math:`5^3` nodes of a regular grid is exact, while a series with
   harmonics up to 2 approximates :math:`|g| - 0.5` within 0.3 only;
3. transition: series with harmonics up to 2 equal to the sheet and its
   :math:`z`-derivative on 5 x 5 nodes of :math:`z = -\\pi/2`, and to the struts
   and their :math:`z`-derivative on :math:`z = \\pi/2`.  Five equispaced nodes
   resolve the harmonics -2 to 2, so these 100 conditions make the join
   :math:`C^1` on the whole planes.  One more condition, the value
   :math:`-\\sqrt{3}/2` at the centre of the vertical strut at :math:`z = 0`,
   brings the struts down into the sheet, and the 24 remaining coefficients
   give the smoothest series.  Without it, the field is positive (empty) in a
   layer below :math:`z = \\pi/2` and the struts do not reach the sheet;
   faitps sets the field to 0 on 25 more points instead, which forces the
   surface through them and nearly fills the transition.

The transition is made between the thickened fields themselves, because the
part changes from a sheet to struts: unlike a transition between two
sheets (see the cylindrical example), there is no single mid-surface to
thicken afterwards.
"""

from itertools import product

import numpy as np

from microgen.shape.implicit_ops import from_field
from microgen.shape.surface_functions import (
    fit_fourier_series,
    fourier_series,
    gyroid,
)

PI = np.pi


def derivative(fit, axis):
    """Derivative of a fitted series along ``axis``, itself a Fourier series."""
    return fourier_series(
        fit.modes, fit.amplitudes * fit.modes[:, axis], fit.phases + 0.5 * PI
    )


# 1. Struts
centre = np.zeros((1, 3))
centre_value = -0.5 * 3**0.5
diagonals = np.array(list(product([-1.0, 1.0], repeat=3)))
# As in faitps, the tube points keep pi/3 <= |h| <= 11 pi/12: away from the
# node at the centre and from the centres of the faces (|h| = pi).
heights = -PI + PI * np.arange(1, 9) / 12
angle, height = np.meshgrid(
    np.linspace(-PI, PI, 16, endpoint=False), np.concatenate([heights, -heights])
)
ring = 0.5 * np.column_stack([np.cos(angle).ravel(), np.sin(angle).ravel()])
h = height.ravel()
tubes = np.vstack(
    [
        np.column_stack([ring[:, 0], ring[:, 1], h]),
        np.column_stack([ring[:, 0], h, ring[:, 1]]),
        np.column_stack([h, ring[:, 0], ring[:, 1]]),
    ]
)
strut_fit = fit_fourier_series(
    np.vstack([centre, diagonals, tubes]),
    np.concatenate([[centre_value], np.full(8, 0.5 * 2**0.5), np.zeros(len(tubes))]),
    max_harmonic=1,
)

# 2. Gyroid sheet, exact on 5 x 5 x 5 nodes
nodes = 2 * PI * np.arange(5) / 5
samples = np.stack(np.meshgrid(nodes, nodes, nodes), -1).reshape(-1, 3)
sheet_fit = fit_fourier_series(
    samples, gyroid(*samples.T) ** 2 - 0.5**2, max_harmonic=2
)

strut, sheet = fourier_series(*strut_fit), fourier_series(*sheet_fit)

# 3. Transition
xy = np.stack(np.meshgrid(nodes, nodes), -1).reshape(-1, 2)
low = np.column_stack([xy, np.full(25, -0.5 * PI)])
high = np.column_stack([xy, np.full(25, 0.5 * PI)])
morph = fourier_series(
    *fit_fourier_series(
        # the centre of the cell is on the axis of the vertical strut
        np.vstack([low, high, centre]),
        np.concatenate([sheet(*low.T), strut(*high.T), [centre_value]]),
        max_harmonic=2,
        derivatives=[
            (2, low, derivative(sheet_fit, 2)(*low.T)),
            (2, high, derivative(strut_fit, 2)(*high.T)),
        ],
    )
)


def field(x, y, z):
    """Sheet below -pi/2, transition in between, struts above pi/2."""
    return np.where(
        z < -0.5 * PI,
        sheet(x, y, z),
        np.where(z > 0.5 * PI, strut(x, y, z), morph(x, y, z)),
    )


shape = from_field(field, bounds=(-3 * PI, 3 * PI) * 3)
mesh = shape.generate_surface_mesh(resolution=120)

# %%
mesh.plot(smooth_shading=True, color="#ef7d2d")
