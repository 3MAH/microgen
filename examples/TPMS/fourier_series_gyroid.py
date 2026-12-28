"""
Gyroid from its Fourier modes
=============================

The closed-form TPMS functions are short truncated Fourier series.
:func:`~microgen.shape.surface_functions.fourier_series` builds a surface
function from a list of integer modes, amplitudes and phases; here the six
modes of the gyroid give back the same sheet as
:func:`~microgen.shape.surface_functions.gyroid`.

Conversely, :func:`~microgen.shape.surface_functions.fit_fourier_series`
finds these modes from samples of the gyroid: among the 13 modes with
harmonics up to 1 (one of each :math:`\\pm m` pair), only the six gyroid
modes get a non-zero amplitude.
"""

import numpy as np

from microgen import Tpms
from microgen.shape.surface_functions import (
    fit_fourier_series,
    fourier_series,
    gyroid,
)

# sin(x) cos(y) = 1/2 sin(x + y) + 1/2 sin(x - y), and sin(u) = cos(u - pi/2)
modes = [
    (1, 1, 0),
    (1, -1, 0),
    (0, 1, 1),
    (0, 1, -1),
    (1, 0, 1),
    (-1, 0, 1),
]
gyroid_series = fourier_series(
    modes=modes,
    amplitudes=[0.5] * len(modes),
    phases=[-0.5 * np.pi] * len(modes),
)

points = np.random.default_rng(0).uniform(-np.pi, np.pi, (3, 1000))
print(f"max difference: {np.abs(gyroid_series(*points) - gyroid(*points)).max():.1e}")

# Fit from 200 samples: (1, 0, -1) stands for (-1, 0, 1), hence the phase +pi/2.
fit = fit_fourier_series(points.T[:200], gyroid(*points[:, :200]), max_harmonic=1)
for mode, amplitude, phase in zip(fit.modes, fit.amplitudes, fit.phases):
    if amplitude > 1e-9:
        print(
            f"mode {tuple(mode.tolist())}: amplitude {amplitude:.3f}, phase {phase / np.pi:+.2f} pi"
        )

geometry = Tpms(
    surface_function=gyroid_series,
    density=0.30,
    resolution=30,
)
shape = geometry.generate_surface_mesh(type_part="sheet")

# %%
shape.plot(smooth_shading=True, color="#ef7d2d")
