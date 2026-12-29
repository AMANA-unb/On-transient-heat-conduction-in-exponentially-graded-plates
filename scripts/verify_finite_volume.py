#!/usr/bin/env python3
"""Check Table 1 with an independent finite-volume spatial discretisation.

For constant C, the dimensionless equation is theta_tau=(p theta_xi)_xi,
p=exp(2 xi), theta(0)=0, theta(1)=1, initially zero in the interior.

N uniform intervals give nodes xi_i=i/N. Interior control volumes have
width dx=1/N. At a face, use the exact material coefficient and the centred
two-point flux p_{i+1/2}(theta_{i+1}-theta_i)/dx. This gives the symmetric
positive tridiagonal Dirichlet matrix A_h for -(p theta_xi)_xi.

Compute the discrete steady state from accumulated face resistances, lift
the boundary values, and diagonalise A_h. Apply exp(-h A_h), (I+h A_h)^-1,
or R_[2/3](h A_h) to the lifted initial vector. These are the same prescribed
time propagators as in the paper, on an independently discretised spatial
operator. Only the lowest 64 matrix modes are needed at t>=10 s; explicit
matrix-tail bounds below report the discarded part.

The comparison reference is a separate Bessel/Brent implementation of the
continuous spectral solution. Both calculations use float64 arithmetic;
this script checks eight-decimal temperature agreement, not the much
smaller high-precision Padé errors printed in the manuscript.

Requirements: Python 3, NumPy and SciPy.
Run: python scripts/verify_finite_volume.py --output output/verification_fv.json
"""

from __future__ import annotations

import argparse
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import j0, j1, y0, y1


LAMBDA = 2.0
XI = 0.25
H = 17.0 / 1600.0  # dimensionless step corresponding to one physical second
TIMES = np.arange(10, 61, 10, dtype=int)
METHODS = ("backward_euler", "exact_time", "pade_2_3")


def factors(z: np.ndarray) -> dict[str, np.ndarray]:
    return {
        "backward_euler": 1.0 / (1.0 + z),
        "exact_time": np.exp(-z),
        "pade_2_3": ((3.0 * z - 24.0) * z + 60.0)
        / (((z + 9.0) * z + 36.0) * z + 60.0),
    }


def sampled_temperatures(steady: float, mode_products: np.ndarray,
                         eigenvalues: np.ndarray) -> dict[str, np.ndarray]:
    return {
        method: np.array([
            steady + np.dot(mode_products, multiplier ** int(j))
            for j in TIMES
        ])
        for method, multiplier in factors(H * eigenvalues).items()
    }


def continuous_reference(n_modes: int) -> dict[str, np.ndarray]:
    """Use the manuscript's Bessel solution; no finite-volume data enter."""
    end_r = np.exp(-LAMBDA / 2.0)
    point_r = np.exp(-LAMBDA * XI / 2.0)
    ell = 1.0 - end_r
    eigenvalues, products = [], []

    def determinant_beta(beta: float) -> float:
        return j1(beta * end_r) * y1(beta) - y1(beta * end_r) * j1(beta)

    def bessel_derivative(kind: str, z: float) -> float:
        return j0(z) - j1(z) / z if kind == "j" else y0(z) - y1(z) / z

    for n in range(1, n_modes + 1):
        lower = np.sqrt((n * np.pi / ell) ** 2 + 0.75)
        upper = np.sqrt((n * np.pi / ell) ** 2 + 0.75 * np.exp(LAMBDA))
        beta = brentq(determinant_beta, lower, upper, xtol=1e-13,
                      rtol=4.0 * np.finfo(float).eps)
        mu = (LAMBDA * beta / 2.0) ** 2
        d_beta = np.pi * end_r / LAMBDA * (
            end_r * bessel_derivative("j", beta * end_r) * y1(beta)
            + j1(beta * end_r) * bessel_derivative("y", beta)
            - end_r * bessel_derivative("y", beta * end_r) * j1(beta)
            - y1(beta * end_r) * bessel_derivative("j", beta)
        )
        d_mu = d_beta * beta / (2.0 * mu)
        x_at_point = np.pi * point_r / LAMBDA * (
            j1(beta * point_r) * y1(beta)
            - y1(beta * point_r) * j1(beta)
        )
        eigenvalues.append(mu)
        products.append(x_at_point / (mu * d_mu))

    steady = np.expm1(-LAMBDA * XI) / np.expm1(-LAMBDA)
    return sampled_temperatures(float(steady), np.array(products),
                                np.array(eigenvalues))


def finite_volume(n_intervals: int, n_modes: int):
    if n_intervals % 4:
        raise ValueError("The comparison node xi=1/4 requires N divisible by 4.")
    if not 1 <= n_modes < n_intervals - 1:
        raise ValueError("Need at least one retained and one omitted matrix mode.")

    face_xi = (np.arange(n_intervals) + 0.5) / n_intervals
    p_faces = np.exp(LAMBDA * face_xi)
    diagonal = p_faces[:-1] + p_faces[1:]
    off_diagonal = -p_faces[1:-1]

    # Work on dx^2 A_h to avoid unnecessarily large matrix entries.
    eig_scaled, eigenvectors = eigh_tridiagonal(
        diagonal, off_diagonal, select="i", select_range=(0, n_modes - 1),
        lapack_driver="stebz", tol=1e-19, check_finite=False,
    )
    eigenvalues = eig_scaled * n_intervals ** 2

    # Constant discrete flux: theta_i=sum_{faces<i}(1/p)/sum_all(1/p).
    # Extended accumulation reduces summation error only; eigenpairs remain
    # float64. This does not import the analytical steady-temperature formula.
    resistances = 1.0 / p_faces.astype(np.longdouble)
    cumulative = np.cumsum(resistances, dtype=np.longdouble)
    steady = np.asarray(cumulative[:-1] / cumulative[-1], dtype=float)
    coefficient = eigenvectors.T @ (-steady)
    point_index = n_intervals // 4 - 1  # unknowns are nodes i=1,...,N-1
    products = eigenvectors[point_index, :] * coefficient
    temperatures = sampled_temperatures(float(steady[point_index]), products,
                                         eigenvalues)

    # By the discrete min-max principle, the first omitted eigenvalue is at
    # least p_min times that of the unit-coefficient Dirichlet difference
    # matrix. Orthogonality and ||w||_infinity <= ||w||_2 give the tail bound.
    lower = 4.0 * p_faces.min() * n_intervals ** 2 * np.sin(
        (n_modes + 1) * np.pi / (2.0 * n_intervals)
    ) ** 2
    log_norm = np.log(np.linalg.norm(steady))
    z = H * lower
    log_bounds = {
        "backward_euler": log_norm - TIMES[0] * np.log1p(z),
        "exact_time": log_norm - TIMES[0] * z,
        "pade_2_3": log_norm + TIMES[0] * np.log(3.0 / z),
    }
    metadata = {
        "uniform_intervals": n_intervals,
        "interior_unknowns": n_intervals - 1,
        "retained_matrix_modes": n_modes,
        "eig_solver": "scipy.linalg.eigh_tridiagonal, LAPACK stebz, tol=1e-19 on dx^2 A_h",
        "omitted_eigenvalue_lower_bound": float(lower),
        "log10_tail_bounds_at_earliest_sample": {
            method: float(value / np.log(10.0))
            for method, value in log_bounds.items()
        },
        "tail_bounds_scope": "Matrix-mode truncation only; not rounding or eigensolver errors.",
    }
    return temperatures, metadata


def run_verification(output_path: Path, n_intervals: int = 8192,
                     n_modes: int = 64) -> dict:
    """Write the finite-volume check and return its full numerical record."""
    reference = continuous_reference(n_modes)
    computed, fv_metadata = finite_volume(n_intervals, n_modes)
    rows = []
    for i, seconds in enumerate(TIMES):
        for method in METHODS:
            ref = float(reference[method][i])
            fv = float(computed[method][i])
            rows.append({
                "time_seconds": int(seconds), "method": method,
                "continuous_spectral": ref, "finite_volume": fv,
                "absolute_difference": abs(fv - ref),
                "reference_8dp": format(ref, ".8f"),
                "finite_volume_8dp": format(fv, ".8f"),
                "same_8dp": format(ref, ".8f") == format(fv, ".8f"),
            })

    result = {
        "purpose": "Independent finite-volume verification of Table 1 temperatures",
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__},
        "parameters": {"Lambda": LAMBDA, "xi": XI, "dimensionless_step": H,
                       "physical_step_seconds": 1, "capacity_model": "constant C"},
        "spatial_scheme": "Node-centred finite volumes with exact exponential face coefficients and centred two-point fluxes; prescribed Dirichlet values 0 and 1.",
        "temporal_scheme": "The three stated scalar propagators applied to the independently assembled symmetric tridiagonal FV matrix after steady-state lifting.",
        "reference": {"method": "Continuous Bessel spectrum with Brent roots and analytic D prime",
                      "modes": n_modes, "arithmetic": "float64"},
        "finite_volume": fv_metadata,
        "max_absolute_difference": max(row["absolute_difference"] for row in rows),
        "number_of_values": len(rows),
        "all_18_temperatures_match_8dp": all(row["same_8dp"] for row in rows),
        "validation_scope": "Temperatures at the six reported times only. Does not independently resolve the much smaller high-precision Padé relative errors.",
        "values": rows,
    }
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--intervals", type=int, default=8192)
    parser.add_argument("--modes", type=int, default=64)
    parser.add_argument("--output", type=Path, default=Path("output/verification_fv.json"))
    args = parser.parse_args()
    result = run_verification(args.output, args.intervals, args.modes)
    print(json.dumps({key: result[key] for key in (
        "number_of_values", "max_absolute_difference",
        "all_18_temperatures_match_8dp")}, indent=2))
    print(f"Results: {args.output}")
    if not result["all_18_temperatures_match_8dp"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
