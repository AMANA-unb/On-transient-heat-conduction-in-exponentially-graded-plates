#!/usr/bin/env python3
"""Reproduce and check the estimated spatial maxima in Figure 2b.

It evaluates the published spectral formula at Lambda=2 and h=17/1600.
Scipy double-precision Bessel functions and bracketed roots are used for the
spatial modes.  The first 32 modal propagator differences are evaluated with
mpmath at 60 decimal digits to avoid cancellation; the remaining differences
are evaluated in double precision.  Every maximum is estimated from all local
maximum candidates on 1001 uniformly spaced spatial points, followed by bounded
scalar optimisation inside the two adjacent grid points.

The main 1024-mode calculation covers both schemes and all 60 time steps.
The requested 512/1024/2048-mode comparison is made at 1, 10, and 60 seconds.
One direct 60-digit, 20-mode calculation at 17 seconds resolves a borderline
last-digit rounding in the existing stored plot data.
Only standard scientific Python packages numpy, scipy, and mpmath are required.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import mpmath as mp
import numpy as np
import scipy
from scipy import optimize, special


LAMBDA = 2.0
H = 17.0 / 1600.0
COUNTS = (512, 1024, 2048)
GRID_POINTS = 1001
MP_DIGITS = 60
MP_MODES = 32
CHECK_TIMES = (1, 10, 60)
SCHEMES = ("pade01", "pade23")
PRINTED = {
    "1": {"pade01": 0.134506, "pade23": 0.03857534},
    "10": {"pade01": 0.01908888, "pade23": 3.888752e-8},
    "60": {"pade01": 2.447396e-7, "pade23": 1.500635e-13},
}


class SpectralError:
    def __init__(self, count: int):
        self.count = count
        self.r1 = np.exp(-LAMBDA / 2)
        ell = 1 - self.r1
        pmin, pmax = 1.0, np.exp(LAMBDA)

        def determinant(beta):
            return (special.j1(beta * self.r1) * special.y1(beta)
                    - special.y1(beta * self.r1) * special.j1(beta))

        roots = []
        for n in range(1, count + 1):
            center = (n * np.pi / ell) ** 2
            lo, hi = np.sqrt(center + 0.75 * pmin), np.sqrt(center + 0.75 * pmax)
            roots.append(optimize.brentq(determinant, lo, hi,
                                         xtol=1e-13,
                                         rtol=4*np.finfo(float).eps))
        self.beta = np.asarray(roots)
        self.mu = (LAMBDA * self.beta / 2) ** 2
        self.z = H * self.mu
        self.jb, self.yb = special.j1(self.beta), special.y1(self.beta)
        jb1, yb1 = special.j1(self.beta*self.r1), special.y1(self.beta*self.r1)
        jbp = special.j0(self.beta) - self.jb/self.beta
        ybp = special.y0(self.beta) - self.yb/self.beta
        jb1p = special.j0(self.beta*self.r1) - jb1/(self.beta*self.r1)
        yb1p = special.y0(self.beta*self.r1) - yb1/(self.beta*self.r1)
        fprime = (self.r1*jb1p*self.yb + jb1*ybp
                  - self.r1*yb1p*self.jb - yb1*jbp)
        # X/(mu D') = 2*r*F(x)/(r1*beta*F'(1)).
        self.prefactor = 2/(self.r1*self.beta*fprime)
        self.grid = np.linspace(0, 1, GRID_POINTS)
        self.basis_grid = self.basis(self.grid)

    def basis(self, xi):
        r = np.exp(-0.5*LAMBDA*np.atleast_1d(xi))
        br = r[:, None]*self.beta[None, :]
        f = special.j1(br)*self.yb - special.y1(br)*self.jb
        values = r[:, None]*self.prefactor[None, :]*f
        values[(np.atleast_1d(xi) == 0) | (np.atleast_1d(xi) == 1)] = 0
        return values

    def difference(self, j: int, scheme: str):
        z = self.z
        if scheme == "pade01":
            factor = 1/(1+z)
        elif scheme == "pade23":
            factor = (60-24*z+3*z*z)/(60+36*z+9*z*z+z*z*z)
        else:
            raise ValueError(scheme)
        with np.errstate(under="ignore"):
            result = factor**j - np.exp(-j*z)
        with mp.workdps(MP_DIGITS):
            hmp = mp.mpf(17)/1600
            for n in range(min(MP_MODES, self.count)):
                # Conversion keeps the independently computed double root;
                # high precision here controls propagator cancellation only.
                zmp = hmp*mp.mpf(float(self.mu[n]))
                if scheme == "pade01":
                    rr = 1/(1+zmp)
                else:
                    rr = (60-24*zmp+3*zmp*zmp)/(60+36*zmp+9*zmp*zmp+zmp**3)
                result[n] = float(rr**j - mp.exp(-j*zmp))
        return result

    def maximum(self, j: int, scheme: str, count: int):
        difference = self.difference(j, scheme)[:count]
        errors = self.basis_grid[:, :count] @ difference
        absolute = np.abs(errors)
        candidates = np.flatnonzero((absolute[1:-1] >= absolute[:-2])
                                    & (absolute[1:-1] >= absolute[2:])) + 1
        idx = int(np.argmax(absolute))
        best_x, best_signed = float(self.grid[idx]), float(errors[idx])

        def signed_error(xi):
            return float(self.basis(xi)[0, :count] @ difference)

        for idx in candidates:
            low, high = self.grid[idx-1], self.grid[idx+1]
            optimum = optimize.minimize_scalar(
                lambda xi: -abs(signed_error(xi)),
                bounds=(float(low), float(high)), method="bounded",
                options={"xatol": 1e-13, "maxiter": 100})
            value = signed_error(optimum.x)
            if abs(value) > abs(best_signed):
                best_x, best_signed = float(optimum.x), value
        return {"xi": best_x, "maximum_absolute_error": abs(best_signed),
                "signed_error": best_signed,
                "grid_candidates": int(len(candidates))}

    def direct_mp_value(self, j: int, xi: float, count: int = 20):
        """Recompute roots, spatial factors, and Padé[2/3] error in 60 digits.

        xi is the location already obtained by scalar optimisation.  This is
        a value check at that location, not a separately certified supremum.
        At j=17 the omitted modal tail is far below the plot-data rounding.
        """
        with mp.workdps(MP_DIGITS):
            ll = mp.mpf(2)
            r1 = mp.exp(-ll/2)
            r = mp.exp(-ll*mp.mpf(float(xi))/2)
            hh = mp.mpf(17)/1600

            def determinant(bb):
                return (mp.besselj(1, bb*r1)*mp.bessely(1, bb)
                        - mp.bessely(1, bb*r1)*mp.besselj(1, bb))

            def derivative(bb):
                j0,j1 = mp.besselj(0,bb),mp.besselj(1,bb)
                y0,y1 = mp.bessely(0,bb),mp.bessely(1,bb)
                j01,j11 = mp.besselj(0,bb*r1),mp.besselj(1,bb*r1)
                y01,y11 = mp.bessely(0,bb*r1),mp.bessely(1,bb*r1)
                return (r1*(j01-j11/(bb*r1))*y1 + j11*(y0-y1/bb)
                        - r1*(y01-y11/(bb*r1))*j1 - y11*(j0-j1/bb))

            terms = []
            for beta0 in self.beta[:count]:
                bb = mp.findroot(determinant, mp.mpf(float(beta0)),
                                 df=derivative, solver="newton",
                                 tol=mp.mpf("1e-50"))
                z = hh*(ll*bb/2)**2
                rr = (60-24*z+3*z*z)/(60+36*z+9*z*z+z**3)
                f = (mp.besselj(1,bb*r)*mp.bessely(1,bb)
                     - mp.bessely(1,bb*r)*mp.besselj(1,bb))
                basis = 2*r*f/(r1*bb*derivative(bb))
                terms.append(basis*(rr**j-mp.exp(-j*z)))
            value = mp.fsum(terms)
            integral_s2 = (1 - 2*(1-mp.exp(-ll))/ll
                           + (1-mp.exp(-2*ll))/(2*ll))/(1-mp.exp(-ll))**2
            kk = mp.sqrt(integral_s2/4)
            beta_next_lower2 = ((count+1)*mp.pi/(1-r1))**2 + mp.mpf(3)/4
            z_next_lower = hh*ll**2*beta_next_lower2/4
            tail_bound = kk/mp.sqrt(hh)*mp.sqrt(z_next_lower)*(3/z_next_lower)**j
            return {"seconds": j, "scheme": "pade23", "modes": count,
                    "decimal_digits": MP_DIGITS, "xi": xi,
                    "signed_error": mp.nstr(value, 50),
                    "absolute_error": mp.nstr(abs(value), 50),
                    "last_included_term": mp.nstr(terms[-1], 20),
                    "omitted_tail_bound_from_equation_20": mp.nstr(tail_bound, 20)}


def run_verification(output_path: Path) -> dict:
    """Write all 60 maxima, convergence checks and a 60-digit value check."""
    started = time.perf_counter()
    spectral = SpectralError(max(COUNTS))
    results = {}
    for j in range(1, 61):
        results[str(j)] = {}
        for scheme in SCHEMES:
            results[str(j)][scheme] = spectral.maximum(j, scheme, 1024)
    comparisons = {}
    for j in CHECK_TIMES:
        comparisons[str(j)] = {}
        for scheme in SCHEMES:
            check = {str(n): (results[str(j)][scheme] if n == 1024
                              else spectral.maximum(j, scheme, n))
                     for n in COUNTS}
            ref = check["2048"]["maximum_absolute_error"]
            for n in COUNTS:
                check[str(n)]["difference_from_2048"] = (
                    check[str(n)]["maximum_absolute_error"] - ref)
            check["printed"] = PRINTED[str(j)][scheme]
            check["1024_minus_printed"] = (
                check["1024"]["maximum_absolute_error"] - check["printed"])
            comparisons[str(j)][scheme] = check
    report = {
        "purpose": "Estimated spatial maxima and modal-convergence checks for Figure 2b",
        "parameters": {"Lambda": LAMBDA, "h": "17/1600", "physical_step_seconds": 1,
                       "grid_points": GRID_POINTS, "base_modes": 1024,
                       "comparison_modes": COUNTS, "comparison_seconds": CHECK_TIMES},
        "arithmetic": {"spatial": "IEEE float64 (scipy Bessel functions and Brent roots)",
                       "temporal_first_modes": MP_MODES,
                       "temporal_decimal_digits": MP_DIGITS,
                       "temporal_remaining_modes": "IEEE float64"},
        "maximum_algorithm": "all grid-local absolute maxima; bounded scalar optimisation over adjacent grid points; xatol=1e-13",
        "software": {"numpy": np.__version__, "scipy": scipy.__version__,
                     "mpmath": mp.__version__},
        "first_eigenvalues": spectral.mu[:4].tolist(),
        "all_60_steps_1024_modes": results,
        "truncation_comparisons": comparisons,
        "direct_high_precision_check": spectral.direct_mp_value(
            17, results["17"]["pade23"]["xi"]),
        "elapsed_seconds": time.perf_counter()-started,
    }
    report["modal_convergence_passed"] = all(
        len({format(samples[str(count)]["maximum_absolute_error"], ".3g")
             for count in COUNTS}) == 1
        for methods in comparisons.values() for samples in methods.values()
    )
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("output/verification_fig2.json"))
    args = parser.parse_args()
    report = run_verification(args.output)
    print(f"Results: {args.output}")
    print(f"Calculated both schemes at 60 times in {report['elapsed_seconds']:.2f} s.")
    for j in CHECK_TIMES:
        pair = report["all_60_steps_1024_modes"][str(j)]
        print(f"t={j:2d} s: Euler={pair['pade01']['maximum_absolute_error']:.10g}; "
              f"Pade[2/3]={pair['pade23']['maximum_absolute_error']:.10g}")
    print("Modal convergence: " + ("PASS" if report["modal_convergence_passed"] else "FAIL"))
    print("Use reproduce.py --check for the complete archived-data comparison.")
    if not report["modal_convergence_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
