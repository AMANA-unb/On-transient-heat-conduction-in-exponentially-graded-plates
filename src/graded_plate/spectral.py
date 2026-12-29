"""Spectral temperatures and heating times for the exponentially graded plate.

Coordinates ``xi`` and gradation ``gradation`` are dimensionless: xi = x/L and
gradation = Lambda = lambda*L. Public time arguments and results are in seconds.
The two storage models use m = 1 (constant volumetric heat capacity) and
m = exp(Lambda*xi) (constant diffusivity), respectively.

The constant-capacity eigenvalues are isolated by the manuscript's min--max
bounds and found with Brent's method. The constant-diffusivity and homogeneous
solutions use their Fourier series. Calculations use IEEE double precision;
the separate table and Figure 2 verification scripts control the much smaller
time-discretisation errors with higher precision.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import optimize, special


Model = Literal["constant_capacity", "constant_diffusivity"]
FloatArray = NDArray[np.float64]
DEFAULT_MODES = 128
_EPS = np.finfo(float).eps
_MODELS = ("constant_capacity", "constant_diffusivity")


@dataclass(frozen=True)
class PlateParameters:
    """Dimensional parameters needed for a normalised temperature calculation.

    The conductivity reference k0 cancels from both dimensionless problems;
    it is therefore not an independent input to these thermal calculations.
    """

    length_m: float = 0.04
    cold_edge_diffusivity_m2_s: float = 1.7e-5

    def __post_init__(self) -> None:
        if not np.isfinite(self.length_m) or self.length_m <= 0:
            raise ValueError("length_m must be finite and positive")
        if (
            not np.isfinite(self.cold_edge_diffusivity_m2_s)
            or self.cold_edge_diffusivity_m2_s <= 0
        ):
            raise ValueError("cold_edge_diffusivity_m2_s must be finite and positive")

    @property
    def time_scale_seconds(self) -> float:
        """Return L**2/a0, the dimensional time corresponding to tau = 1."""
        return self.length_m**2 / self.cold_edge_diffusivity_m2_s


DEFAULT_PARAMETERS = PlateParameters()


def _validate_gradation(gradation: float) -> float:
    value = float(gradation)
    if not np.isfinite(value) or not -2.0 <= value <= 2.0:
        raise ValueError("gradation must be finite and within the verified range [-2, 2]")
    return value


def _coordinates(xi: ArrayLike) -> FloatArray:
    values = np.asarray(xi, dtype=float)
    if not np.all(np.isfinite(values)) or np.any((values < 0) | (values > 1)):
        raise ValueError("xi must contain finite coordinates in [0, 1]")
    return values


def _scalar_or_array(values: FloatArray) -> float | FloatArray:
    return float(values) if values.ndim == 0 else values


def steady_profile(xi: ArrayLike, gradation: float) -> float | FloatArray:
    """Return S(xi), including the exact homogeneous limit S = xi at Lambda = 0."""
    positions = _coordinates(xi)
    lam = _validate_gradation(gradation)
    result = positions.copy() if lam == 0 else np.expm1(-lam * positions) / np.expm1(-lam)
    return _scalar_or_array(np.asarray(result))


def _asymptotic_pq(z: FloatArray) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray]:
    """Return the large-argument J1/Y1 factors P, Q and their derivatives.

    This branch is used only when abs(Lambda) < 0.01, where every argument
    exceeds 600. Ten terms make the omitted asymptotic terms smaller than
    double-precision round-off. Using the phase difference directly avoids
    subtracting almost equal, very large Bessel arguments near Lambda = 0.
    """
    p, q = np.ones_like(z), np.zeros_like(z)
    dp, dq = np.zeros_like(z), np.zeros_like(z)
    coefficient = 1.0
    inverse = 1.0 / z
    for k in range(1, 10):
        coefficient *= (4.0 - (2 * k - 1) ** 2) / (8.0 * k)
        sign = (-1.0) ** (k // 2)
        term = sign * coefficient * inverse**k
        if k % 2 == 0:
            p += term
            dp -= k * term * inverse
        else:
            q += term
            dq -= k * term * inverse
    return p, q, dp, dq


def _small_gradation_cross_product(
    phase: FloatArray, lam: float, positions: FloatArray
) -> tuple[FloatArray, FloatArray]:
    """Scaled Bessel cross-product and its derivative with respect to phase.

    ``phase`` is beta*ell; positions is a flattened spatial vector. The
    returned arrays have shape (number of positions, number of modes).
    """
    ell = abs(np.expm1(-lam / 2.0))
    beta = phase / ell
    r = np.exp(-0.5 * lam * positions)
    u = beta[None, :] * r[:, None]
    p, q, dp, dq = _asymptotic_pq(beta)
    pu, qu, dpu, dqu = _asymptotic_pq(u)
    delta_per_phase = -np.expm1(-0.5 * lam * positions) / ell
    delta = delta_per_phase[:, None] * phase[None, :]
    a = pu * p + qu * q
    b = pu * q - qu * p
    da = (r[:, None] * (dpu * p + dqu * q) + pu * dp + qu * dq) / ell
    db = (r[:, None] * (dpu * q - dqu * p) + pu * dq - qu * dp) / ell
    sine, cosine = np.sin(delta), np.cos(delta)
    value = a * sine + b * cosine
    derivative = da * sine + db * cosine + delta_per_phase[:, None] * (a * cosine - b * sine)
    return value, derivative


@dataclass(frozen=True)
class _Spectrum:
    gradation: float
    model: Model
    eigenvalues: FloatArray
    phase: FloatArray | None = None
    beta: FloatArray | None = None
    prefactor: FloatArray | None = None
    small_gradation: bool = False

    def amplitudes(self, positions: FloatArray) -> FloatArray:
        """Return the products c_n*X_n(xi), with one spatial point per row."""
        lam = self.gradation
        n = np.arange(1, self.eigenvalues.size + 1, dtype=float)
        if self.model == "constant_diffusivity" or lam == 0:
            values = (
                (2.0 * (-1.0) ** n * n * np.pi / self.eigenvalues)[None, :]
                * np.exp(0.5 * lam * (1.0 - positions))[:, None]
                * np.sin(np.pi * positions[:, None] * n[None, :])
            )
        elif self.small_gradation:
            assert self.phase is not None and self.prefactor is not None
            cross_product, _ = _small_gradation_cross_product(self.phase, lam, positions)
            values = (
                np.exp(0.25 * lam * (1.0 - positions))[:, None]
                * cross_product * self.prefactor[None, :]
            )
        else:
            assert self.beta is not None and self.prefactor is not None
            r = np.exp(-0.5 * lam * positions)
            argument = r[:, None] * self.beta[None, :]
            cross_product = (
                special.j1(argument) * special.y1(self.beta)[None, :]
                - special.y1(argument) * special.j1(self.beta)[None, :]
            )
            values = r[:, None] * cross_product * self.prefactor[None, :]
        # The boundary values are prescribed exactly, rather than obtained
        # by cancellation of a truncated floating-point series.
        values[(positions == 0.0) | (positions == 1.0), :] = 0.0
        return values


@lru_cache(maxsize=256)
def _spectrum(gradation: float, model: Model, modes: int) -> _Spectrum:
    lam = _validate_gradation(gradation)
    if model not in _MODELS:
        raise ValueError(f"model must be one of {_MODELS}")
    if isinstance(modes, bool) or not isinstance(modes, (int, np.integer)) or modes < 1:
        raise ValueError("modes must be a positive integer")
    n = np.arange(1, modes + 1, dtype=float)
    if model == "constant_diffusivity" or lam == 0.0:
        mu = (n * np.pi) ** 2 + lam**2 / 4.0
        mu.setflags(write=False)
        return _Spectrum(lam, model, mu)

    r1 = np.exp(-lam / 2.0)
    ell = abs(np.expm1(-lam / 2.0))
    pmin, pmax = min(1.0, np.exp(lam)), max(1.0, np.exp(lam))
    small_gradation = abs(lam) < 0.01

    def determinant(phase: float) -> float:
        if small_gradation:
            value, _ = _small_gradation_cross_product(np.array([phase]), lam, np.array([1.0]))
            return float(value[0, 0])
        beta = phase / ell
        return float(special.j1(beta * r1) * special.y1(beta)
                     - special.y1(beta * r1) * special.j1(beta))

    roots = np.empty(modes, dtype=float)
    for index, order in enumerate(n):
        centre = (order * np.pi) ** 2
        lower = np.sqrt(centre + 0.75 * pmin * ell**2)
        upper = np.sqrt(centre + 0.75 * pmax * ell**2)
        # Outward round the rigorous brackets. Near the homogeneous limit
        # their mathematical width can be smaller than one floating-point ulp.
        margin = 32.0 * _EPS * max(1.0, upper)
        roots[index] = optimize.brentq(
            determinant, lower - margin, upper + margin,
            xtol=5e-15, rtol=4.0 * _EPS,
        )
    mu = (lam / (2.0 * ell)) ** 2 * roots**2
    beta = roots / ell
    if small_gradation:
        _, derivative = _small_gradation_cross_product(roots, lam, np.array([1.0]))
        prefactor = 2.0 / (roots * derivative[0])
    else:
        jb, yb = special.j1(beta), special.y1(beta)
        jb1, yb1 = special.j1(beta * r1), special.y1(beta * r1)
        jbp, ybp = special.j0(beta) - jb / beta, special.y0(beta) - yb / beta
        jb1p = special.j0(beta * r1) - jb1 / (beta * r1)
        yb1p = special.y0(beta * r1) - yb1 / (beta * r1)
        derivative = r1 * jb1p * yb + jb1 * ybp - r1 * yb1p * jb - yb1 * jbp
        prefactor = 2.0 / (r1 * beta * derivative)
    for values in (mu, roots, beta, prefactor):
        values.setflags(write=False)
    return _Spectrum(lam, model, mu, roots, beta, prefactor, small_gradation)


def modal_eigenvalues(
    gradation: float, model: Model = "constant_capacity", modes: int = DEFAULT_MODES
) -> FloatArray:
    """Return the requested eigenvalues; the returned copy may be modified."""
    return _spectrum(float(gradation), model, modes).eigenvalues.copy()


def temperature(
    xi: ArrayLike,
    time_s: float,
    gradation: float,
    model: Model = "constant_capacity",
    parameters: PlateParameters = DEFAULT_PARAMETERS,
    modes: int = DEFAULT_MODES,
) -> float | FloatArray:
    """Evaluate the normalised temperature at one time in seconds.

    A scalar coordinate gives a float; an array retains its shape. The
    interior initial temperature is imposed exactly at zero time. The hot
    boundary is assigned its prescribed post-step value, including at zero.
    For positive times the caller controls spectral truncation with ``modes``;
    128 modes comfortably resolve the Figure 3 profiles and heating times.
    """
    positions = _coordinates(xi)
    if not np.isfinite(time_s) or time_s < 0.0:
        raise ValueError("time_s must be finite and non-negative")
    spectrum = _spectrum(float(gradation), model, modes)
    if time_s == 0.0:
        result = np.where(positions == 1.0, 1.0, 0.0)
    else:
        tau = time_s / parameters.time_scale_seconds
        with np.errstate(under="ignore"):
            factors = np.exp(-tau * spectrum.eigenvalues)
        transient = spectrum.amplitudes(positions.reshape(-1)) @ factors
        result = np.asarray(steady_profile(positions, gradation)) + transient.reshape(positions.shape)
    return _scalar_or_array(np.asarray(result))


def heating_time(
    gradation: float,
    model: Model = "constant_capacity",
    xi: float = 0.25,
    fraction: float = 0.9,
    parameters: PlateParameters = DEFAULT_PARAMETERS,
    modes: int = DEFAULT_MODES,
) -> float:
    """Return the first time, in seconds, to reach ``fraction`` of S(xi).

    The physical temperature at each interior point rises monotonically for
    these initial and boundary data. A bracketed solve therefore selects the
    unique first crossing. Reference cold-edge properties stay fixed while
    changing gradation; changing its sign is not turning over the same plate.
    """
    if not np.isfinite(xi) or not 0.0 < xi < 1.0:
        raise ValueError("heating_time requires an interior coordinate 0 < xi < 1")
    if not np.isfinite(fraction) or not 0.0 < fraction < 1.0:
        raise ValueError("fraction must lie strictly between 0 and 1")
    spectrum = _spectrum(float(gradation), model, modes)
    steady = float(steady_profile(xi, gradation))
    amplitudes = spectrum.amplitudes(np.array([xi]))[0]
    scale = parameters.time_scale_seconds

    def residual(time_s: float) -> float:
        if time_s == 0.0:
            return -fraction * steady
        with np.errstate(under="ignore"):
            return float((1.0 - fraction) * steady
                         + amplitudes @ np.exp(-spectrum.eigenvalues * time_s / scale))

    upper = scale
    while residual(upper) < 0.0:
        upper *= 2.0
    return float(optimize.brentq(residual, 0.0, upper, xtol=1e-11, rtol=4.0 * _EPS))
