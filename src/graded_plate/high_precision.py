"""High-precision constant-capacity spectrum and reproduction of Table 1.

The dimensional variables are x and t. Here xi=x/L, tau=a0*t/L**2 and
Lambda=lambda*L. The problem is theta_tau=(exp(Lambda*xi)*theta_xi)_xi,
with boundary values zero and one and zero initial temperature in the
interior. Subtracting the steady state gives the homogeneous modal problem.

All spectral calculations use a private mpmath context. Table 1 uses 40
decimal digits and the minimum number of modes satisfying the manuscript's
uniform truncation bound with tolerance 1e-18. Recording 40-digit numerical
values does not certify 40 accurate digits: the truncation bound is reported
separately, and does not include arithmetic or root-finding errors.

Public interfaces
-----------------
temperature_constant_c(...): one temperature with its truncation metadata.
ConstantCapacitySpectrum(...): the same calculation with cached modes.
generate_table1(output_dir): CSV, JSON and a LaTeX table in output_dir.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from decimal import Decimal, localcontext
import json
from pathlib import Path
from typing import Any, Callable

import mpmath


PROPAGATORS = ("pade01", "exact", "pade23")

# These are the reported four-decimal data already supplied in the manuscript.
# Sladek's column consists of graphical estimates transcribed by Wang; it is
# not a fresh reading of Sladek's figures and is not a constant-a reference.
REPORTED_SLADEK_VIA_WANG = (
    "0.1871", "0.3281", "0.3800", "0.3986", "0.4019", "0.4053", "0.4581",
)
REPORTED_WANG = (
    "0.3915", "0.4497", "0.4546", "0.4550", "0.4551", "0.4551", "0.4551",
)
EXPECTED_EXACT_4DP = (
    "0.4093", "0.4523", "0.4549", "0.4550", "0.4551", "0.4551",
)
EXPECTED_ERROR_3SF = {
    "pade01": ("4.37", "0.577", "0.0627", "0.00613", "5.67e-4", "5.08e-5"),
    "pade23": ("3.67e-6", "7.96e-7", "7.15e-8", "5.74e-9", "4.31e-10", "3.12e-11"),
}


def _number(ctx: Any, value: Any):
    """Accept decimal strings or simple fractions without a binary-float seed."""
    if isinstance(value, str) and "/" in value:
        numerator, denominator = value.split("/", 1)
        return ctx.mpf(numerator.strip()) / ctx.mpf(denominator.strip())
    if isinstance(value, float):
        return ctx.mpf(str(value))
    return ctx.mpf(value)


def _propagator_name(name: str) -> str:
    aliases = {
        "exact": "exact", "exp": "exact", "exponential": "exact",
        "pade01": "pade01", "pade_01": "pade01", "[0/1]": "pade01",
        "backward_euler": "pade01",
        "pade23": "pade23", "pade_23": "pade23", "[2/3]": "pade23",
        "pade_2_3": "pade23",
    }
    try:
        return aliases[name.lower()]
    except KeyError as exc:
        raise ValueError("propagator must be exact, pade01 or pade23") from exc


def _brent(ctx: Any, function: Callable, lower: Any, upper: Any):
    """Brent--Dekker iteration in the supplied arbitrary-precision context.

    Inverse quadratic interpolation or a secant step is accepted only when
    it preserves sufficient progress inside the bracket; otherwise bisect.
    No double-precision root or external floating-point solver is used.
    """
    a, b = lower, upper
    fa, fb = function(a), function(b)
    if fa == 0:
        return a
    if fb == 0:
        return b
    if fa * fb > 0:
        raise ArithmeticError("The analytical eigenvalue interval does not bracket a root.")
    if abs(fa) < abs(fb):
        a, b, fa, fb = b, a, fb, fa
    c, fc = a, fa
    d = c
    bisected = True

    for _ in range(300):
        tolerance = 4 * ctx.eps * (1 + abs(b))
        if fb == 0 or abs(b - a) <= tolerance:
            return b
        if fa != fc and fb != fc:
            s = (
                a * fb * fc / ((fa - fb) * (fa - fc))
                + b * fa * fc / ((fb - fa) * (fb - fc))
                + c * fa * fb / ((fc - fa) * (fc - fb))
            )
        else:
            s = b - fb * (b - a) / (fb - fa)

        admissible_end = (3 * a + b) / 4
        inside = min(admissible_end, b) < s < max(admissible_end, b)
        insufficient_progress = (
            (bisected and abs(s - b) >= abs(b - c) / 2)
            or (not bisected and abs(s - b) >= abs(c - d) / 2)
            or (bisected and abs(b - c) < tolerance)
            or (not bisected and abs(c - d) < tolerance)
        )
        if not inside or insufficient_progress:
            s = (a + b) / 2
            bisected = True
        else:
            bisected = False

        fs = function(s)
        d, c, fc = c, b, fb
        if fa * fs < 0:
            b, fb = s, fs
        else:
            a, fa = s, fs
        if abs(fa) < abs(fb):
            a, b, fa, fb = b, a, fb, fa
    raise ArithmeticError("Brent iteration did not converge at the requested precision.")


@dataclass(frozen=True)
class TemperatureResult:
    """Numerical value and an a priori bound for the discarded spectral tail.

    Values are mpmath numbers from the spectrum's private context. 'modes'
    is the minimum N selected by the stated bound; previous_tail_bound is
    the bound at N-1 and is None when no modes are required. The bound is
    not an interval enclosure for root-finding or finite-precision errors.
    """

    temperature: Any
    modes: int
    tail_bound: Any
    previous_tail_bound: Any
    propagator: str
    tau: Any
    step: Any
    steps: Any
    dps: int


@dataclass(frozen=True)
class _Mode:
    mu: Any
    beta: Any
    coefficient: Any


class ConstantCapacitySpectrum:
    """Cached constant-C spectrum, with quadrature-free modal coefficients.

    The bracket construction is implemented where the manuscript's
    disjoint-interval condition holds (including Lambda=+/-2); Lambda=0
    uses the homogeneous Fourier modes. This is not a general root isolator
    for arbitrary gradation strengths. The default cap of 512 modes prevents
    an accidentally prohibitive request at very early times. Table 1 needs
    no more than 32 retained modes.
    """

    def __init__(self, Lambda=2, dps: int = 40, tolerance="1e-18",
                 max_modes: int = 512):
        if dps < 25:
            raise ValueError("Use at least 25 decimal digits for this high-precision solver.")
        self.ctx = mpmath.mp.clone()
        self.ctx.dps = int(dps)
        self.dps = int(dps)
        self.Lambda = _number(self.ctx, Lambda)
        self.tolerance = _number(self.ctx, tolerance)
        self.max_modes = int(max_modes)
        if not self.ctx.isfinite(self.Lambda):
            raise ValueError("Lambda must be finite.")
        if not 0 < self.tolerance < 1:
            raise ValueError("tolerance must lie strictly between zero and one.")
        if self.max_modes < 1:
            raise ValueError("max_modes must be positive.")
        self._modes: list[_Mode] = []
        self.p_min = self.ctx.exp(min(self.Lambda, 0))
        self.p_max = self.ctx.exp(max(self.Lambda, 0))

        if self.Lambda == 0:
            self.end_r = self.ctx.one
            self.ell = self.ctx.zero
            integral_s_squared = self.ctx.mpf(1) / 3
        else:
            self.end_r = self.ctx.exp(-self.Lambda / 2)
            self.ell = abs(1 - self.end_r)
            if self.ell**2 * (self.p_max - self.p_min) >= 4 * self.ctx.pi**2:
                raise ValueError("The analytical eigenvalue brackets are not disjoint for this Lambda.")
            # The elementary integral of S^2 has cancellation near Lambda=0.
            # Extra digits are used only in this exceptional small-parameter
            # evaluation; the Lambda=2 benchmark stays at the requested dps.
            extra = max(0, int(-2 * self.ctx.log10(abs(self.Lambda))) + 8)
            with self.ctx.extradps(extra if abs(self.Lambda) < self.ctx.mpf("0.01") else 0):
                denominator = -self.ctx.expm1(-self.Lambda)
                integral_s_squared = (
                    1 - 2 * denominator / self.Lambda
                    - self.ctx.expm1(-2 * self.Lambda) / (2 * self.Lambda)
                ) / denominator**2
            integral_s_squared = +integral_s_squared
        self.K = self.ctx.sqrt(integral_s_squared / (4 * self.p_min))

    def steady(self, xi):
        xi = _number(self.ctx, xi)
        if self.Lambda == 0:
            return xi
        return self.ctx.expm1(-self.Lambda * xi) / self.ctx.expm1(-self.Lambda)

    def _determinant_beta(self, beta):
        c = self.ctx
        return (c.besselj(1, beta * self.end_r) * c.bessely(1, beta)
                - c.bessely(1, beta * self.end_r) * c.besselj(1, beta))

    def _next_mode(self) -> _Mode:
        c = self.ctx
        n = len(self._modes) + 1
        if self.Lambda == 0:
            mu = (n * c.pi)**2
            return _Mode(mu, None, c.mpf(2 * (-1)**n))

        lower = c.sqrt((n * c.pi / self.ell)**2 + 3 * self.p_min / 4)
        upper = c.sqrt((n * c.pi / self.ell)**2 + 3 * self.p_max / 4)
        beta = _brent(c, self._determinant_beta, lower, upper)
        mu = (self.Lambda * beta / 2)**2
        br = beta * self.end_r
        j1b, y1b = c.besselj(1, beta), c.bessely(1, beta)
        j1r, y1r = c.besselj(1, br), c.bessely(1, br)
        djb, dyb = c.besselj(0, beta) - j1b / beta, c.bessely(0, beta) - y1b / beta
        djr, dyr = c.besselj(0, br) - j1r / br, c.bessely(0, br) - y1r / br
        d_beta = c.pi * self.end_r / self.Lambda * (
            self.end_r * djr * y1b + j1r * dyb
            - self.end_r * dyr * j1b - y1r * djb
        )
        d_mu = d_beta * beta / (2 * mu)
        return _Mode(mu, beta, 1 / (mu * d_mu))

    def _mode(self, n: int) -> _Mode:
        if n < 1:
            raise ValueError("Mode indices start at one.")
        while len(self._modes) < n:
            self._modes.append(self._next_mode())
        return self._modes[n - 1]

    def eigenvalue(self, n: int):
        """Return the nth eigenvalue, computing and caching preceding modes."""
        return self._mode(n).mu

    def _mode_product(self, n: int, xi):
        c = self.ctx
        mode = self._mode(n)
        if self.Lambda == 0:
            root = c.sqrt(mode.mu)
            return mode.coefficient * c.sin(root * xi) / root
        r = c.exp(-self.Lambda * xi / 2)
        beta = mode.beta
        x_mode = c.pi * r / self.Lambda * (
            c.besselj(1, beta * r) * c.bessely(1, beta)
            - c.bessely(1, beta * r) * c.besselj(1, beta)
        )
        return mode.coefficient * x_mode

    def _factor(self, z, propagator: str):
        if propagator == "exact":
            return self.ctx.exp(-z)
        if propagator == "pade01":
            return 1 / (1 + z)
        return (60 - 24*z + 3*z*z) / (60 + 36*z + 9*z*z + z*z*z)

    def _tail_bound(self, n: int, h, j, propagator: str):
        c = self.ctx
        z_first = h * self.eigenvalue(n + 1)
        if propagator == "exact":
            z = max(z_first, 1 / (2*j))
            supremum_bound = c.sqrt(z) * c.exp(-j*z)
        elif propagator == "pade01":
            z = max(z_first, 1 / (2*j - 1))
            supremum_bound = c.sqrt(z) / (1 + z)**j
        else:
            supremum_bound = c.sqrt(z_first) * (3 / z_first)**j
        return self.K / c.sqrt(h) * supremum_bound

    def temperature(self, xi, tau, propagator: str = "exact",
                    step="17/1600", steps=None) -> TemperatureResult:
        """Evaluate at tau>0 with a minimum-mode uniform tail bound.

        Use decimal or fraction strings when exact input ratios matter.
        For Padé propagators tau/step must be a positive integer. 'steps',
        when supplied, is checked against tau/step rather than replacing tau.
        Exact propagation also permits non-integer positive tau/step.
        """
        c = self.ctx
        xi, tau, h = (_number(c, item) for item in (xi, tau, step))
        method = _propagator_name(propagator)
        if not (c.isfinite(xi) and 0 <= xi <= 1):
            raise ValueError("xi must lie in [0, 1].")
        if not (c.isfinite(tau) and c.isfinite(h) and tau > 0 and h > 0):
            raise ValueError("tau and step must be finite and strictly positive.")
        j = tau / h
        if steps is not None:
            requested = _number(c, steps)
            if abs(j - requested) > 32*c.eps*max(1, abs(j)):
                raise ValueError("steps is inconsistent with tau/step.")
            j = requested
        if method != "exact":
            integer_j = c.nint(j)
            if j < 1 or abs(j - integer_j) > 32*c.eps*max(1, abs(j)):
                raise ValueError("Padé propagation requires a positive integer number of steps.")
            j = integer_j
        if xi == 0 or xi == 1:
            return TemperatureResult(xi, 0, c.zero, None, method, tau, h, j, self.dps)

        previous = None
        for n in range(self.max_modes + 1):
            bound = self._tail_bound(n, h, j, method)
            if bound <= self.tolerance:
                break
            previous = bound
        else:
            raise ArithmeticError(
                f"The uniform tail target needs more than {self.max_modes} modes; "
                "very early times can require a much larger truncation."
            )

        terms = []
        for k in range(1, n + 1):
            mu = self.eigenvalue(k)
            amplification = (c.exp(-mu*tau) if method == "exact"
                             else self._factor(h*mu, method)**j)
            terms.append(self._mode_product(k, xi) * amplification)
        value = self.steady(xi) + c.fsum(terms)
        return TemperatureResult(value, n, bound, previous, method, tau, h, j, self.dps)


def temperature_constant_c(xi, tau, Lambda=2, dps: int = 40,
                           tolerance="1e-18", propagator: str = "exact",
                           step="17/1600", steps=None) -> TemperatureResult:
    """Convenience wrapper; use ConstantCapacitySpectrum to reuse cached roots."""
    spectrum = ConstantCapacitySpectrum(Lambda=Lambda, dps=dps, tolerance=tolerance)
    return spectrum.temperature(xi, tau, propagator=propagator, step=step, steps=steps)


def _full(ctx: Any, value: Any) -> str:
    return ctx.nstr(value, n=ctx.dps, strip_zeros=False, min_fixed=-1000, max_fixed=1000)


def _temperature_4dp(value: str) -> str:
    with localcontext() as context:
        context.prec = 60
        return format(Decimal(value).quantize(Decimal("0.0001")), "f")


def _error_3sf(value: str) -> str:
    number = Decimal(value)
    if number == 0:
        return "0"
    with localcontext() as context:
        context.prec = 60
        number = number.quantize(Decimal(1).scaleb(number.adjusted() - 2))
        exponent = number.adjusted()
        if exponent <= -4 or exponent >= 4:
            return f"{number.scaleb(-exponent):.2f}e{exponent}"
        return format(number, "f")


def _latex_error(value: str) -> str:
    if "e" not in value:
        return value
    mantissa, exponent = value.split("e")
    return rf"${mantissa}\times10^{{{int(exponent)}}}$"


def _latex_table(rows: list[dict[str, Any]]) -> str:
    lines = [
        "% Generated by scripts/table1.py; requires booktabs and the cited bibliography keys.",
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{Dimensionless temperatures for constant $C$ at $\xi=1/4$ and $\Lambda=2$. "
        r"Temperatures are shown to four decimal places. The Pad\'e errors "
        r"$E=100|\theta-\theta_{\mathrm{exact}}|/\theta_{\mathrm{exact}}$ "
        r"are calculated before rounding and reported to three significant figures. "
        r"The Sladek temperatures are graphical estimates transcribed by Wang et al.~\cite{Wang2006} "
        r"from Figs.~4 and~5 of Ref.~\cite{Sladek2003}.}",
        r"\label{tab:temperatures}",
        r"\small",
        r"\setlength{\tabcolsep}{2pt}",
        r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}cccccccc@{}}",
        r"\toprule",
        r" & \multicolumn{5}{c}{Temperature, $\theta$} & \multicolumn{2}{c}{Error, $E$ (\%)} \\",
        r"\cmidrule(lr){2-6}\cmidrule(l){7-8}",
        r"$t$ (s) & Sladek et al.~\cite{Sladek2003} & Wang et al.~\cite{Wang2006} "
        r"& Pad\'e~$[0/1]$ & Exact & Pad\'e~$[2/3]$ & Pad\'e~$[0/1]$ & Pad\'e~$[2/3]$ \\",
        r"\midrule",
    ]
    for row in rows:
        if row["time_seconds"] == "infinity":
            lines.append(r"\midrule")
            seconds = r"$\infty$"
        else:
            seconds = str(row["time_seconds"])
        cells = [seconds, row["sladek_via_wang_reported"], row["wang_reported"]]
        cells.extend(_temperature_4dp(row[f"theta_{method}"]) for method in PROPAGATORS)
        cells.extend(_latex_error(_error_3sf(row[f"error_{method}_percent"]))
                     for method in ("pade01", "pade23"))
        lines.append(" & ".join(cells) + r" \\")
    lines.extend([r"\bottomrule", r"\end{tabular*}", r"\end{table}", ""])
    return "\n".join(lines)


def generate_table1(output_dir: Path) -> dict[str, Any]:
    """Write full numerical values, provenance, validation and the printed table.

    The three files are placed directly in output_dir. The returned summary
    is JSON-serialisable and uses relative filenames. Discrepancies from the
    supplied manuscript are reported, never repaired by replacing results.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    spectrum = ConstantCapacitySpectrum(Lambda=2, dps=40, tolerance="1e-18")
    ctx = spectrum.ctx
    xi, step = _number(ctx, "1/4"), _number(ctx, "17/1600")
    rows: list[dict[str, Any]] = []
    diagnostics: list[str] = []
    counts: dict[str, list[int]] = {method: [] for method in PROPAGATORS}

    for index, seconds in enumerate(range(10, 61, 10)):
        tau = seconds * step
        evaluated = {
            method: spectrum.temperature(xi, tau, propagator=method, step=step, steps=seconds)
            for method in PROPAGATORS
        }
        exact = evaluated["exact"].temperature
        row: dict[str, Any] = {
            "time_seconds": seconds,
            "dimensionless_time": _full(ctx, tau),
            "sladek_via_wang_reported": REPORTED_SLADEK_VIA_WANG[index],
            "wang_reported": REPORTED_WANG[index],
        }
        for method, result in evaluated.items():
            row[f"theta_{method}"] = _full(ctx, result.temperature)
            row[f"modes_{method}"] = result.modes
            row[f"tail_bound_{method}"] = ctx.nstr(result.tail_bound, 40)
            row[f"previous_tail_bound_{method}"] = (
                ctx.nstr(result.previous_tail_bound, 40)
                if result.previous_tail_bound is not None else None
            )
            counts[method].append(result.modes)
            if result.tail_bound > spectrum.tolerance:
                diagnostics.append(f"{seconds}s {method}: tail bound exceeds the target.")
            if result.previous_tail_bound is not None and result.previous_tail_bound <= spectrum.tolerance:
                diagnostics.append(f"{seconds}s {method}: the selected mode count is not minimal.")
            expected = (REPORTED_WANG[index] if method == "pade01" else EXPECTED_EXACT_4DP[index])
            if _temperature_4dp(row[f"theta_{method}"]) != expected:
                diagnostics.append(f"{seconds}s {method}: printed temperature differs from the manuscript.")
        for method in ("pade01", "pade23"):
            error = 100 * abs(evaluated[method].temperature - exact) / abs(exact)
            row[f"error_{method}_percent"] = _full(ctx, error)
            printed = _error_3sf(row[f"error_{method}_percent"])
            if printed != EXPECTED_ERROR_3SF[method][index]:
                diagnostics.append(f"{seconds}s {method}: three-significant-figure error is {printed}.")
        rows.append(row)

    steady = _full(ctx, spectrum.steady(xi))
    steady_row: dict[str, Any] = {
        "time_seconds": "infinity", "dimensionless_time": "infinity",
        "sladek_via_wang_reported": REPORTED_SLADEK_VIA_WANG[-1],
        "wang_reported": REPORTED_WANG[-1],
    }
    for method in PROPAGATORS:
        steady_row.update({f"theta_{method}": steady, f"modes_{method}": 0,
                           f"tail_bound_{method}": "0", f"previous_tail_bound_{method}": None})
    steady_row.update({"error_pade01_percent": "0", "error_pade23_percent": "0"})
    rows.append(steady_row)

    maxima = {method: max(values) for method, values in counts.items()}
    expected_maxima = {"pade01": 18, "exact": 4, "pade23": 32}
    if maxima != expected_maxima:
        diagnostics.append(f"Maximum mode counts {maxima} differ from {expected_maxima}.")
    summary = {
        "passed": not diagnostics, "dps": 40, "tolerance": "1e-18",
        "number_of_transient_temperatures": 18,
        "mode_counts": counts, "max_modes": maxima,
        "diagnostics": diagnostics,
        "files": {"csv": "table1_full_precision.csv", "json": "table1.json", "latex": "table1.tex"},
    }
    document = {
        "description": "Reproduction of Table 1 from the continuous constant-C spectrum.",
        "parameters": {"Lambda": "2", "xi": "1/4", "dimensionless_step": "17/1600",
                       "physical_step_seconds": "1", "L_metres": "0.04",
                       "a0_square_metres_per_second": "0.000017", "lambda_per_metre": "50"},
        "numerical_method": {
            "library": "mpmath", "version": mpmath.__version__, "decimal_digits": 40,
            "root_solver": "Brent-Dekker in the 40-digit context, using the analytical eigenvalue brackets",
            "modal_coefficients": "1/(mu_n D_prime(mu_n)); D_prime is differentiated analytically",
            "truncation": "Minimum N satisfying equation (20), with tolerance 1e-18",
            "precision_scope": "40-digit computed values are retained. The tail target does not certify 40 correct digits and excludes arithmetic and root-finding errors.",
            "error_definition": "100*abs(theta_Pade-theta_exact)/abs(theta_exact), before display rounding",
        },
        "literature_data": {
            "Sladek2003_via_Wang2006": "Only the four-decimal graphical estimates already supplied in the manuscript are transcribed. Wang obtained them from Sladek Figs. 4 and 5; no new graph reading is performed.",
            "Wang2006": "The reported four-decimal constant-capacity temperatures supplied in the manuscript.",
            "Cao2012": "Concerns the constant-diffusivity comparison and is not a numerical-data column in this constant-capacity table. No Cao values are invented or reconstructed here.",
        },
        "validation": summary,
        "rows": rows,
    }
    (output_dir / "table1.json").write_text(
        json.dumps(document, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    fieldnames = [
        "time_seconds", "dimensionless_time", "sladek_via_wang_reported", "wang_reported",
        "theta_pade01", "theta_exact", "theta_pade23",
        "error_pade01_percent", "error_pade23_percent",
    ]
    for method in PROPAGATORS:
        fieldnames.extend((f"modes_{method}", f"tail_bound_{method}", f"previous_tail_bound_{method}"))
    with (output_dir / "table1_full_precision.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    (output_dir / "table1.tex").write_text(_latex_table(rows), encoding="utf-8")
    return summary
