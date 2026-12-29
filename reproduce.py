#!/usr/bin/env python3
"""Recalculate the manuscript results and write a reproducibility report."""

from __future__ import annotations

import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

# Small, independent linear algebra operations benefit from avoiding a large
# thread pool. Explicit user settings take precedence over these defaults.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(variable, "1")

REPOSITORY = Path(__file__).resolve().parent
sys.path.insert(0, str(REPOSITORY / "src"))

import numpy as np  # noqa: E402

from graded_plate.high_precision import generate_table1  # noqa: E402
from graded_plate.plots import generate_figures  # noqa: E402
from graded_plate.spectral import steady_profile, temperature  # noqa: E402
from scripts.verify_fig2 import run_verification as verify_fig2  # noqa: E402
from scripts.verify_finite_volume import run_verification as verify_fv  # noqa: E402


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def significant(value: str, digits: int = 3) -> Decimal:
    with localcontext() as context:
        context.prec = 60
        number = Decimal(value)
        if number == 0:
            return number
        return number.quantize(Decimal(1).scaleb(number.adjusted() - digits + 1))


def source_hashes() -> dict[str, str]:
    """Identify the actual calculation and reference files used in this run."""
    paths = [REPOSITORY / "reproduce.py", REPOSITORY / "requirements.txt"]
    paths += list((REPOSITORY / "src").rglob("*.py"))
    paths += list((REPOSITORY / "scripts").glob("*.py"))
    paths += [path for path in (REPOSITORY / "data/reference").iterdir() if path.is_file()]
    return {
        str(path.relative_to(REPOSITORY)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(paths)
    }


def git_commit() -> str | None:
    if not (REPOSITORY / ".git").exists():
        return None
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=REPOSITORY,
            capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (FileNotFoundError, subprocess.CalledProcessError):
        return None


def write_report(output: Path, report: dict) -> None:
    (output / "verification_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    lines = [
        "# Reproduction report", "",
        "**Overall result: " + ("PASS" if report["passed"] else "FAIL") + "**", "",
        f"Manuscript: {report['manuscript_title']}", "",
        f"Reference snapshot: {report['manuscript_snapshot_date']}.", "",
        f"Completed in {report['elapsed_seconds']:.2f} seconds. "
        f"Git commit: `{report['git_commit'] or 'not in a Git checkout'}`.", "",
        "## Checks", "",
        "| Check | Result | Observed | Acceptance criterion |",
        "|---|---|---|---|",
    ]
    for row in report["checks"]:
        observed = str(row["observed"]).replace("|", " / ")
        lines.append(f"| {row['name']} | {'PASS' if row['passed'] else 'FAIL'} | "
                     f"{observed} | {row['criterion']} |")
    lines += [
        "", "## Interpretation", "",
        "The Table 1 calculation uses 40 decimal digits and a uniform modal-tail "
        "target of 1e-18. These are working precision and a truncation bound, "
        "not a claim of 40 certified digits. The finite-volume comparison "
        "independently checks temperatures; it does not resolve the much smaller "
        "Padé relative errors. Figure 2 contains numerically estimated spatial "
        "maxima, with the stated grid refinement and mode-count comparison.", "",
        "A successful run reproduces the checks listed above. It does not replace "
        "the scientific review in `docs/REVIEW_COUTINHO.md`.", "",
        "## Environment", "",
    ]
    lines.extend(f"- {key}: `{value}`" for key, value in report["environment"].items())
    lines += [
        "", "## Detailed records", "",
        "- `table1.json`: numerical values, retained modes and tail bounds.",
        "- `verification_fv.json`: finite-volume temperatures and matrix-tail bounds.",
        "- `verification_fig2.json`: all 120 maxima, mode comparisons and the 17 s high-precision check.",
        "- `figure2_max_errors.csv`: the 60 time steps, both maximum-error estimates and their spatial locations.",
        "- `figure3_profiles.csv` and `figure3_t90.csv`: recomputed Figure 3 data.",
        "- `constant_diffusivity_samples.csv`: the other storage model at the six sampling times.",
        "- `verification_report.json`: these checks, detailed comparison records and source hashes.",
        "",
    ]
    (output / "verification_report.md").write_text("\n".join(lines), encoding="utf-8")


def reproduce(output: Path) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    checks: list[dict] = []
    detail: dict = {}

    def check(name: str, passed: bool, observed, criterion: str) -> None:
        checks.append({"name": name, "passed": bool(passed),
                       "observed": observed, "criterion": criterion})

    print("[1/5] Table 1: 40-digit spectrum and minimum-mode tail control", flush=True)
    table_summary = generate_table1(output)
    table = json.loads((output / "table1.json").read_text())
    check("Table 1 calculation", table_summary["passed"],
          table_summary["diagnostics"] or "18 temperatures and 12 errors reproduced",
          "All reported temperatures and errors agree after the prescribed rounding")
    check("Table 1 mode counts", table_summary["max_modes"] == {"pade01": 18, "exact": 4, "pade23": 32},
          table_summary["max_modes"], "Maximum retained counts: Euler 18; exact 4; Padé [2/3] 32")

    printed_table = read_csv(REPOSITORY / "data/reference/table1_manuscript.csv")
    table_mismatches = []
    for row, printed in zip(table["rows"], printed_table, strict=True):
        for method in ("pade01", "exact", "pade23"):
            with localcontext() as context:
                context.prec = 60
                rounded = format(Decimal(row[f"theta_{method}"]).quantize(Decimal("0.0001")), "f")
            if rounded != printed[method]:
                table_mismatches.append(f"{row['time_seconds']} s / {method}: {rounded}")
        for method in ("pade01", "pade23"):
            if significant(row[f"error_{method}_percent"]) != Decimal(printed[f"{method}_relative_error_percent"]):
                table_mismatches.append(f"{row['time_seconds']} s / {method} error")
    check("Table 1 against archived manuscript data", not table_mismatches,
          table_mismatches or "All seven rows agree", "Four decimal places; errors to three significant figures")

    print("[2/5] Independent finite-volume check: 8192 intervals, 64 matrix modes", flush=True)
    fv = verify_fv(output / "verification_fv.json")
    table_by_time = {row["time_seconds"]: row for row in table["rows"] if isinstance(row["time_seconds"], int)}
    method_map = {"backward_euler": "pade01", "exact_time": "exact", "pade_2_3": "pade23"}
    fv_checks = []
    for row in fv["values"]:
        high_precision = table_by_time[row["time_seconds"]][f"theta_{method_map[row['method']]}"]
        with localcontext() as context:
            context.prec = 60
            difference = abs(Decimal(str(row["finite_volume"])) - Decimal(high_precision))
            high_8dp = format(Decimal(high_precision).quantize(Decimal("0.00000001")), "f")
        fv_checks.append({"time_seconds": row["time_seconds"], "method": row["method"],
                          "absolute_difference_from_40_digit_spectrum": str(difference),
                          "same_8dp": high_8dp == row["finite_volume_8dp"]})
    max_fv = max(float(row["absolute_difference_from_40_digit_spectrum"]) for row in fv_checks)
    check("Finite volumes versus 40-digit spectrum", max_fv < 1.7e-9 and len(fv_checks) == 18,
          f"maximum absolute difference {max_fv:.10g}", "18 temperatures; difference below 1.7e-9")
    check("Finite-volume display agreement", all(row["same_8dp"] for row in fv_checks),
          f"{sum(row['same_8dp'] for row in fv_checks)}/18 match", "All 18 temperatures match to eight decimal places")
    detail["finite_volume_against_high_precision"] = fv_checks

    print("[3/5] Figure 2: both propagators at all 60 times and mode convergence", flush=True)
    fig2 = verify_fig2(output / "verification_fig2.json")
    rounded_comparisons = []
    for seconds, methods in fig2["truncation_comparisons"].items():
        for method, samples in methods.items():
            values = {n: format(samples[n]["maximum_absolute_error"], ".3g") for n in ("512", "1024", "2048")}
            rounded_comparisons.append({"time_seconds": int(seconds), "method": method,
                                        "rounded_3sf": values, "passed": len(set(values.values())) == 1})
    check("Figure 2 modal convergence", all(row["passed"] for row in rounded_comparisons),
          "512, 1024 and 2048 modes at 1, 10 and 60 s",
          "Three significant figures unchanged for both propagators")
    detail["figure2_convergence"] = rounded_comparisons
    plot_mismatches = []
    for printed in read_csv(REPOSITORY / "data/reference/figure2_manuscript.csv"):
        seconds = printed["time_seconds"]
        for method in ("pade01", "pade23"):
            computed = fig2["all_60_steps_1024_modes"][seconds][method]["maximum_absolute_error"]
            if seconds == "17" and method == "pade23":
                computed = fig2["direct_high_precision_check"]["absolute_error"]
            with localcontext() as context:
                context.prec = 65
                target = Decimal(printed[method])
                half_unit = Decimal(5).scaleb(target.as_tuple().exponent - 1)
                difference = abs(Decimal(str(computed)) - target)
            if difference > half_unit:
                plot_mismatches.append({"time_seconds": seconds, "method": method,
                                        "computed": str(computed), "printed": str(target)})
    check("Figure 2 archived plot data", not plot_mismatches,
          plot_mismatches or "All 120 values agree with stored rounding",
          "Half a unit in the last stored digit; direct 60-digit value at 17 s")
    detail["figure2_plot_mismatches"] = plot_mismatches

    print("[4/5] Figures 1–3, profiles and heating times", flush=True)
    figures = generate_figures(output)
    detail["figures"] = figures
    profiles = read_csv(output / "figure3_profiles.csv")
    profile_reference = read_csv(REPOSITORY / "data/reference/figure3_profiles_manuscript.csv")
    profile_differences = []
    for row, reference in zip(profiles, profile_reference, strict=True):
        for column, ref_column in (("xi", "xi"), ("theta_constant_capacity", "constant_capacity"),
                                   ("theta_constant_diffusivity", "constant_diffusivity"),
                                   ("theta_steady", "steady")):
            profile_differences.append(abs(float(row[column]) - float(reference[ref_column])))
    profile_max = max(profile_differences)
    check("Figure 3 profiles", len(profiles) == 101 and profile_max <= 5.01e-10,
          f"101 positions; maximum difference {profile_max:.5g}",
          "Stored nine-decimal values agree within rounding and 1e-12 floating-point allowance")

    heating = read_csv(output / "figure3_t90.csv")
    heating_reference = read_csv(REPOSITORY / "data/reference/figure3_t90_manuscript.csv")
    heating_differences = []
    for row, reference in zip(heating, heating_reference, strict=True):
        for column, ref_column in (("Lambda", "gradation"),
                                   ("t90_constant_capacity_s", "constant_capacity_seconds"),
                                   ("t90_constant_diffusivity_s", "constant_diffusivity_seconds")):
            heating_differences.append(abs(float(row[column]) - float(reference[ref_column])))
    heating_max = max(heating_differences)
    check("Figure 3 heating-time curves", len(heating) == 81 and heating_max <= 5.01e-10,
          f"81 gradations; maximum difference {heating_max:.5g} s",
          "Stored nine-decimal values agree within rounding and 1e-12 floating-point allowance")

    positions = np.array([0.1, 0.25, 0.5, 0.75, 0.9])
    symmetry_errors = []
    homogeneous_errors = []
    for seconds in (1, 10, 60):
        for lam in (0.05, 0.5, 1.0, 2.0):
            plus = temperature(positions, seconds, lam, "constant_diffusivity") / steady_profile(positions, lam)
            minus = temperature(positions, seconds, -lam, "constant_diffusivity") / steady_profile(positions, -lam)
            symmetry_errors.append(float(np.max(np.abs(plus - minus))))
        homogeneous_errors.append(float(np.max(np.abs(
            temperature(positions, seconds, 0.0, "constant_capacity")
            - temperature(positions, seconds, 0.0, "constant_diffusivity")
        ))))
    check("Constant-diffusivity sign symmetry", max(symmetry_errors) < 2e-12,
          f"maximum absolute normalised difference {max(symmetry_errors):.5g}",
          "theta/S unchanged under Lambda -> -Lambda at sampled positions and times")
    check("Homogeneous limit", max(homogeneous_errors) < 2e-14,
          f"maximum difference {max(homogeneous_errors):.5g}",
          "Both models coincide at Lambda=0")
    samples = [{"time_seconds": seconds,
                "theta_constant_diffusivity": format(temperature(0.25, seconds, 2.0, "constant_diffusivity"), ".17g")}
               for seconds in range(10, 61, 10)]
    with (output / "constant_diffusivity_samples.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(samples[0]))
        writer.writeheader()
        writer.writerows(samples)

    print("[5/5] Writing verification reports and source fingerprints", flush=True)
    environment = {"python": platform.python_version(), "platform": platform.platform()}
    for package in ("numpy", "scipy", "mpmath", "matplotlib"):
        environment[package] = importlib.metadata.version(package)
    report = {
        "manuscript_title": "On transient heat conduction in exponentially graded plates",
        "manuscript_snapshot_date": "2026-12-28", "git_commit": git_commit(),
        "passed": all(item["passed"] for item in checks), "checks": checks,
        "environment": environment, "elapsed_seconds": time.perf_counter() - started,
        "details": detail, "source_sha256": source_hashes(),
    }
    write_report(output, report)
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=REPOSITORY / "output")
    parser.add_argument("--check", action="store_true",
                        help="Return a non-zero exit status if a numerical check fails.")
    args = parser.parse_args()
    report = reproduce(args.output_dir.resolve())
    passed = sum(item["passed"] for item in report["checks"])
    print(f"{'PASS' if report['passed'] else 'FAIL'}: {passed}/{len(report['checks'])} checks; "
          f"{report['elapsed_seconds']:.2f} s")
    print(f"Report: {args.output_dir.resolve() / 'verification_report.md'}")
    return 1 if args.check and not report["passed"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
