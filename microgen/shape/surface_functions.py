"""Periodic surface functions.

Closed-form triply periodic minimal surfaces (TPMS) and 2D honeycombs, and
generic triply periodic surfaces defined by a truncated Fourier series
(:func:`fourier_series`, :func:`fit_fourier_series`).  The latter are triply
periodic but, in general, not minimal: they are not TPMS in the strict sense,
even though they are used through :class:`~microgen.shape.tpms.Tpms`.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from itertools import product
from typing import NamedTuple

import autograd.numpy as np
import numpy as onp
from autograd.numpy import cos, sin

from ._frep_grf import _FrepGRF, _lex_positive_modes


def gyroid(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Gyroid.

    .. math::
       sin(x) cos(y) + sin(y) cos(z) + sin(z) cos(x) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.gyroid,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return sin(x) * cos(y) + sin(y) * cos(z) + sin(z) * cos(x)


def schwarz_p(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Schwarz P.

    .. math::
       cos(x) + cos(y) + cos(z) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.schwarz_p,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return cos(x) + cos(y) + cos(z)


def schwarz_d(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Schwarz D.

    .. math::
       sin(x) sin(y) sin(z) + sin(x) cos(y) cos(z) +\
          cos(x) sin(y) cos(z) + cos(x) cos(y) sin(z) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.schwarz_d,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return (
        sin(x) * sin(y) * sin(z)
        + sin(x) * cos(y) * cos(z)
        + cos(x) * sin(y) * cos(z)
        + cos(x) * cos(y) * sin(z)
    )


def neovius(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Neovius.

    .. math::
        3 cos(x) + cos(y) + cos(z) + 4 cos(x) cos(y) cos(z) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.neovius,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return 3 * cos(x) + cos(y) + cos(z) + 4 * cos(x) * cos(y) * cos(z)


def schoen_iwp(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Schoen IWP.

    .. math::
       2 (cos(x) cos(y) + cos(y) cos(z) + cos(z) cos(x)) \
        - (cos(2 x) + cos(2 y) + cos(2 z)) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.schoen_iwp,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return 2 * (cos(x) * cos(y) + cos(y) * cos(z) + cos(z) * cos(x)) - (
        cos(2 * x) + cos(2 * y) + cos(2 * z)
    )


def schoen_frd(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Schoen FRD.

    .. math::
       4 cos(x) cos(y) cos(z) \
        - (cos(2 x) cos(2 y) + cos(2 y) cos(2 z) + cos(2 z) cos(2 x)) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.schoen_frd,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return 4 * cos(x) * cos(y) * cos(z) - (
        cos(2 * x) * cos(2 * y) + cos(2 * y) * cos(2 * z) + cos(2 * z) * cos(2 * x)
    )


def fischer_koch_s(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Fischer-Koch S.

    .. math::
       cos(2 x) sin(y) cos(z) + cos(x) cos(2 y) sin(z) + sin(x) cos(y) cos(2 z) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.fischer_koch_s,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return (
        cos(2 * x) * sin(y) * cos(z)
        + cos(x) * cos(2 * y) * sin(z)
        + sin(x) * cos(y) * cos(2 * z)
    )


def pmy(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """PMY.

    .. math::
       2 cos(x) cos(y) cos(z) + sin(2 x) sin(y) + sin(x) sin(2 z) + sin(2 y) sin(z) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.pmy,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return (
        2 * cos(x) * cos(y) * cos(z)
        + sin(2 * x) * sin(y)
        + sin(x) * sin(2 * z)
        + sin(2 * y) * sin(z)
    )


def honeycomb(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Honneycomb.

    .. math::
       sin(x) cos(y) + sin(y) + cos(z) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.honeycomb,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return sin(x) * cos(y) + sin(y) + cos(z)


def lidinoid(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Lidinoid.

    .. math::
       0.5 (sin(2 x) cos(y) sin(z) +
            sin(2 y) cos(z) sin(x) +
            sin(2 z) cos(x) sin(y)) -
       0.5 (cos(2 x) cos(2 y) +
            cos(2 y) cos(2 z) +
            cos(2 z) cos(2 x)) + 0.3 = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.lidinoid,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return (
        0.5
        * (
            sin(2 * x) * cos(y) * sin(z)
            + sin(2 * y) * cos(z) * sin(x)
            + sin(2 * z) * cos(x) * sin(y)
        )
        - 0.5
        * (cos(2 * x) * cos(2 * y) + cos(2 * y) * cos(2 * z) + cos(2 * z) * cos(2 * x))
        + 0.3
    )


def split_p(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Split P.

    .. math::
       1.1 (sin(2 x) cos(y) sin(z) +
            sin(2 y) cos(z) sin(x) +
            sin(2 z) cos(x) sin(y)) -
       0.2 (cos(2 x) cos(2 y) +
            cos(2 y) cos(2 z) +
            cos(2 z) cos(2 x)) -
       0.4 (cos(2 x) + cos(2 y) + cos(2 z)) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.split_p,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return (
        1.1
        * (
            sin(2 * x) * cos(y) * sin(z)
            + sin(2 * y) * cos(z) * sin(x)
            + sin(2 * z) * cos(x) * sin(y)
        )
        - 0.2
        * (cos(2 * x) * cos(2 * y) + cos(2 * y) * cos(2 * z) + cos(2 * z) * cos(2 * x))
        - 0.4 * (cos(2 * x) + cos(2 * y) + cos(2 * z))
    )


def honeycomb_gyroid(x: np.ndarray, y: np.ndarray, _: np.ndarray) -> np.ndarray:
    """Honeycomb Gyroid.

    .. math::
       sin(x) cos(y) + sin(y) + cos(x) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.honeycomb_gyroid,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return sin(x) * cos(y) + sin(y) + cos(x)


def honeycomb_schwarz_p(x: np.ndarray, y: np.ndarray, _: np.ndarray) -> np.ndarray:
    """Honeycomb Schwarz P.

    .. math::
       cos(x) + cos(y) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.honeycomb_schwarz_p,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return cos(x) + cos(y)


def honeycomb_schwarz_d(x: np.ndarray, y: np.ndarray, _: np.ndarray) -> np.ndarray:
    """Honneycomb Schwarz D.

    .. math::
       cos(x) cos(y) + sin(x) sin(y) + sin(x) cos(y) + cos(x) sin(y) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.honeycomb_schwarz_d,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return cos(x) * cos(y) + sin(x) * sin(y) + sin(x) * cos(y) + cos(x) * sin(y)


def honeycomb_schoen_iwp(x: np.ndarray, y: np.ndarray, _: np.ndarray) -> np.ndarray:
    """Honneycomb Schoen IWP.

    .. math::
       cos(x) cos(y) + cos(y) + cos(x) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.honeycomb_schoen_iwp,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return cos(x) * cos(y) + cos(y) + cos(x)


def honeycomb_lidinoid(x: np.ndarray, y: np.ndarray, _: np.ndarray) -> np.ndarray:
    """Honeycomb Lidinoid.

    .. math::
       1.1 (sin(2 x) cos(y) + sin(2 y) sin(x) + cos(x) sin(y))
       - (cos(2 x) cos(2 y) + cos(2 y) + cos(2 x)) = 0

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.honeycomb_lidinoid,
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    return 1.1 * (sin(2 * x) * cos(y) + sin(2 * y) * sin(x) + cos(x) * sin(y)) - (
        cos(2 * x) * cos(2 * y) + cos(2 * y) + cos(2 * x)
    )


def fourier_series(
    modes: Sequence[Sequence[int]],
    amplitudes: Sequence[float],
    phases: Sequence[float] | None = None,
    constant: float = 0.0,
) -> Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray]:
    r"""Triply periodic surface function defined by a truncated Fourier series.

    .. math::
       \sum_i A_i \cos(h_i x + k_i y + l_i z + \varphi_i) + c = 0

    Every mode :math:`(h_i, k_i, l_i)` is a triplet of integers, so the field
    is :math:`2\pi`-periodic along each axis and the returned function can be
    used as the ``surface_function`` of :class:`~microgen.shape.tpms.Tpms`,
    like the closed-form functions of this module.  The surface is triply
    periodic but, in general, not minimal.

    A sine term is a cosine of phase :math:`-\pi/2`, and a product of
    harmonics expands into sum and difference modes, e.g.
    :math:`\sin(x) \cos(y) = \tfrac{1}{2} \sin(x + y) + \tfrac{1}{2} \sin(x - y)`.

    :param modes: ``(K, 3)`` integer reciprocal-lattice indices
        :math:`(h_i, k_i, l_i)`
    :param amplitudes: ``(K,)`` amplitudes :math:`A_i`
    :param phases: ``(K,)`` phases :math:`\varphi_i` in radians (default: 0)
    :param constant: constant term :math:`c`
    :return: surface function ``f(x, y, z)``
    :raises ValueError: if a mode is not an integer triplet, or if the number
        of amplitudes or phases differs from the number of modes

    .. jupyter-execute::
       :hide-code:

       import microgen

       geometry = microgen.Tpms(
           surface_function=microgen.surface_functions.fourier_series(
               modes=[(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (2, 1, 0)],
               amplitudes=[1.0, 1.0, 1.0, 0.8, 0.5],
               phases=[0.0, 0.0, 0.0, 1.0, -1.5],
           ),
           offset=0.3,
           resolution=30,
       )
       shape = geometry.sheet

       shape.plot(color='white')
    """
    modes_arr = onp.asarray(modes, dtype=float)
    if modes_arr.ndim != 2 or modes_arr.shape[1] != 3:  # noqa: PLR2004
        err_msg = f"modes must have shape (K, 3), got {modes_arr.shape}"
        raise ValueError(err_msg)
    if not onp.array_equal(modes_arr, onp.round(modes_arr)):
        err_msg = "modes must be integers for the field to be periodic"
        raise ValueError(err_msg)
    amplitudes_arr = onp.asarray(amplitudes, dtype=float)
    phases_arr = (
        onp.zeros(len(modes_arr))
        if phases is None
        else onp.asarray(phases, dtype=float)
    )
    for name, arr in (("amplitudes", amplitudes_arr), ("phases", phases_arr)):
        if arr.shape != (len(modes_arr),):
            err_msg = f"{name} must have shape ({len(modes_arr)},), got {arr.shape}"
            raise ValueError(err_msg)

    # Tpms feeds the surface function with 2*pi/cell_size-scaled coordinates,
    # hence the 2*pi period here.
    return _FrepGRF(
        modes=modes_arr.astype(onp.int64),
        amplitudes=amplitudes_arr,
        phases=phases_arr,
        threshold=-float(constant),
        cell_size=onp.full(3, 2.0 * onp.pi),
    ).evaluate


class FourierCoefficients(NamedTuple):
    """Modes, amplitudes, phases and constant of a truncated Fourier series.

    The fields follow the arguments of :func:`fourier_series`, so
    ``fourier_series(*coefficients)`` builds the surface function.
    """

    modes: onp.ndarray
    amplitudes: onp.ndarray
    phases: onp.ndarray
    constant: float


def fit_fourier_series(
    points: Sequence[Sequence[float]],
    values: Sequence[float],
    max_harmonic: int = 1,
    *,
    derivatives: Sequence[tuple[int, Sequence[Sequence[float]], Sequence[float]]] = (),
) -> FourierCoefficients:
    r"""Fit a truncated Fourier series to values and partial derivatives.

    The series has every integer mode with :math:`|h|, |k|, |l| \le n`
    (:math:`n` = ``max_harmonic``), one of each :math:`\pm m` pair, i.e.
    :math:`(2n+1)^3` real coefficients :math:`a_m, b_m` of

    .. math::
       f(\mathbf{x}) = \sum_m a_m \cos(m \cdot \mathbf{x})
       + b_m \sin(m \cdot \mathbf{x}).

    The conditions are :math:`f(\mathbf{p}_i) = v_i` and, for each
    ``(axis, points, values)`` of ``derivatives``,
    :math:`\partial f / \partial x_{\text{axis}}(\mathbf{p}_j) = d_j`.
    Coordinates are in the :math:`2\pi`-periodic cell of
    :func:`fourier_series`.

    * More conditions than coefficients: least-squares fit.
    * Fewer conditions: the conditions hold exactly, and the free coefficients
      give the smoothest series, minimizing
      :math:`\sum_m (1 + |m|^2)^2 (a_m^2 + b_m^2)`, a Sobolev :math:`H^2`
      norm.  No value is imposed away from the given points.

    With :math:`n = 2`, the values and normal derivatives on 5 x 5 equispaced
    nodes of a plane :math:`x_{\text{axis}} = c` fix the restriction of the
    series to that whole plane (5 nodes resolve the harmonics -2 to 2), so a
    piecewise field switching to this series at :math:`c` is :math:`C^1` on
    the whole plane.

    Building triply periodic surfaces by fitting a Fourier polynomial to
    point values was proposed by Ausheva et al. [1]_, with the
    `faitps <https://codeberg.org/okaleniuk/faitps>`_ code by O. Kaleniuk;
    the derivative conditions and the smoothest interpolant are specific to
    this function.

    .. [1] Ausheva N., Sydorenko Yu., Kaleniuk O., Van den Ecker P.,
       Gerashchenko O. (2026). Construction of 3D models for additive
       manufacturing based on three-periodic surfaces of the Fourier
       polynomial. *Strength of Materials and Theory of Structures*, 116,
       120-132. https://doi.org/10.32347/2410-2547.2026.116.120-132

    :param points: ``(N, 3)`` points where the value is imposed
    :param values: ``(N,)`` imposed values
    :param max_harmonic: largest harmonic :math:`n` along each axis
    :param derivatives: ``(axis, points, values)`` triplets imposing the
        derivative along ``axis`` (0, 1 or 2) at ``(M, 3)`` points
    :return: :class:`FourierCoefficients`; ``fourier_series(*result)`` is the
        fitted surface function
    :raises ValueError: if ``max_harmonic`` is negative, an axis is not 0, 1
        or 2, or points and values have inconsistent shapes

    .. jupyter-execute::

       import numpy as np
       from microgen.shape.surface_functions import fit_fourier_series, gyroid

       points = np.random.default_rng(0).uniform(-np.pi, np.pi, (200, 3))
       fit = fit_fourier_series(points, gyroid(*points.T), max_harmonic=1)
       kept = fit.amplitudes > 1e-9
       print(fit.modes[kept], fit.amplitudes[kept], fit.phases[kept])
    """
    if max_harmonic < 0:
        err_msg = f"max_harmonic must be non-negative, got {max_harmonic}"
        raise ValueError(err_msg)
    harmonics = range(-max_harmonic, max_harmonic + 1)
    all_modes = onp.array(list(product(harmonics, repeat=3)), dtype=onp.int64)
    modes = all_modes[_lex_positive_modes(all_modes)]

    def rows(axis, pts, vals):
        pts = onp.asarray(pts, dtype=float)
        vals = onp.asarray(vals, dtype=float)
        if pts.ndim != 2 or pts.shape[1] != 3 or vals.shape != (len(pts),):  # noqa: PLR2004
            err_msg = (
                f"points must have shape (N, 3) and values (N,), "
                f"got {pts.shape} and {vals.shape}"
            )
            raise ValueError(err_msg)
        angles = pts @ modes.T
        if axis is None:
            return onp.hstack(
                [onp.ones((len(pts), 1)), onp.cos(angles), onp.sin(angles)]
            ), vals
        if axis not in (0, 1, 2):
            err_msg = f"derivative axis must be 0, 1 or 2, got {axis}"
            raise ValueError(err_msg)
        m = modes[:, axis]
        return onp.hstack(
            [onp.zeros((len(pts), 1)), -m * onp.sin(angles), m * onp.cos(angles)]
        ), vals

    blocks = [rows(None, points, values)]
    blocks += [rows(axis, pts, vals) for axis, pts, vals in derivatives]
    matrix = onp.vstack([b[0] for b in blocks])
    rhs = onp.concatenate([b[1] for b in blocks])

    # Scaling the columns by 1 / (1 + |m|^2) turns the minimum-norm solution
    # of lstsq into the H^2-smoothest one; a full-rank least-squares fit is
    # unchanged by the scaling.
    scale = 1.0 / (1.0 + (modes**2).sum(axis=1))
    scale = onp.concatenate([[1.0], scale, scale])
    coefficients = scale * onp.linalg.lstsq(matrix * scale, rhs, rcond=None)[0]

    a, b = onp.split(coefficients[1:], 2)
    # a cos t + b sin t = R cos(t - atan2(b, a))
    return FourierCoefficients(
        modes=modes,
        amplitudes=onp.hypot(a, b),
        phases=-onp.arctan2(b, a),
        constant=float(coefficients[0]),
    )
