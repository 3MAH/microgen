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
   cell centre, :math:`\\sqrt{2}/2` at its corners and 0 on three tubes of
   radius 0.5 along the axes;
2. sheet: :math:`g^2 - 0.5^2`, with :math:`g` the gyroid.  It has the same
   surfaces :math:`|g| = 0.5` as :math:`|g| - 0.5`, but no kink: the square
   of the six gyroid modes only has harmonics up to 2, so the fit on the
   :math:`5^3` nodes of a regular grid is exact, while a series with
   harmonics up to 2 approximates :math:`|g| - 0.5` within 0.3 only;
3. transition: series with harmonics up to 2 equal to the sheet and its
   :math:`z`-derivative on 5 x 5 nodes of :math:`z = -\\pi/2`, and to the struts
   and their :math:`z`-derivative on :math:`z = \\pi/2`.  Five equispaced nodes
   resolve the harmonics -2 to 2, so these 100 conditions make the join
   :math:`C^1` on the whole planes.  The 25 remaining coefficients give the
   smoothest series; faitps sets the field to 0 on 25 more points instead,
   which forces the surface through them.

The transition is made between the thickened fields themselves, because the
part changes from a sheet to a skeletal: unlike a transition between two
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
corners = np.array(list(product([-1.0, 1.0], repeat=3)))
angle, height = np.meshgrid(
    np.linspace(-PI, PI, 16, endpoint=False), np.linspace(-PI, PI, 16)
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
    np.vstack([np.zeros((1, 3)), corners, tubes]),
    np.concatenate([[-0.5 * 3**0.5], np.full(8, 0.5 * 2**0.5), np.zeros(len(tubes))]),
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
        np.vstack([low, high]),
        np.concatenate([sheet(*low.T), strut(*high.T)]),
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


shape = from_field(
    field, bounds=(-2 * PI, 2 * PI, -2 * PI, 2 * PI, -2.5 * PI, 2.5 * PI)
)
mesh = shape.generate_surface_mesh(resolution=100)

# %%
mesh.plot(smooth_shading=True, color="#ef7d2d")
