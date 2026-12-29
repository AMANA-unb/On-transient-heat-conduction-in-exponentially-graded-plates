"""Recreate the three manuscript figures and CSV data for Figures 2b and 3.

Figure 2b reads the independently verified modal-error calculation from
``output_dir/verification_fig2.json``. It never substitutes values read from
the published drawing. Figure 3 is recomputed with :mod:`graded_plate.spectral`.
The Figure 2b CSV preserves both maximum errors and their spatial locations.
PNG and vector PDF files share the same axes, labels and line styles.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.ticker import LogFormatterMathtext, NullLocator, StrMethodFormatter
import numpy as np
from numpy.typing import NDArray

from .spectral import DEFAULT_MODES, DEFAULT_PARAMETERS, heating_time, steady_profile, temperature


GRAPHITE = "#1d1d1d"
RED = "#c63426"
GREY = "#bfbfbf"
FloatArray = NDArray[np.float64]
_STYLE: dict[str, Any] = {
    "font.family": "serif",
    "font.serif": ["DejaVu Serif"],
    "mathtext.fontset": "dejavuserif",
    "font.size": 10.5,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "axes.linewidth": 0.8,
    "axes.edgecolor": GRAPHITE,
    "axes.labelcolor": GRAPHITE,
    "text.color": GRAPHITE,
    "xtick.color": GRAPHITE,
    "ytick.color": GRAPHITE,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "legend.fontsize": 10,
    "legend.frameon": False,
    "lines.linewidth": 1.8,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
}


def _save_figure(figure: Figure, output_dir: Path, number: int) -> dict[str, str]:
    paths: dict[str, str] = {}
    for extension in ("png", "pdf"):
        path = output_dir / f"figure{number}.{extension}"
        options: dict[str, Any] = {"bbox_inches": "tight", "pad_inches": 0.09}
        if extension == "png":
            options["dpi"] = 300
        else:
            options["metadata"] = {
                "Title": f"Graded plate heat conduction — Figure {number}",
                "Creator": "graded_plate.plots",
                "CreationDate": None,
                "ModDate": None,
            }
        figure.savefig(path, **options)
        paths[f"figure{number}_{extension}"] = path.name
    plt.close(figure)
    return paths


def _axes_pair() -> tuple[Figure, tuple[Axes, Axes]]:
    figure, axes = plt.subplots(1, 2, figsize=(9.1, 3.8), layout="constrained")
    figure.set_constrained_layout_pads(w_pad=0.05, h_pad=0.04, wspace=0.11)
    for label, axis in zip(("(a)", "(b)"), axes):
        axis.set_title(label, pad=10)
        axis.tick_params(which="both", top=False, right=False, length=3.5, pad=5)
        axis.grid(False)
    return figure, (axes[0], axes[1])


def _figure1() -> Figure:
    """Plate geometry, dimensional boundary labels and insulated edges."""
    figure, axis = plt.subplots(figsize=(4.6, 4.6))
    axis.set_aspect("equal")
    axis.set_xlim(-0.68, 1.42)
    axis.set_ylim(-0.56, 1.43)
    axis.axis("off")
    axis.add_patch(Rectangle((0, 0), 1, 1, fill=False, edgecolor=GRAPHITE, linewidth=1.35))
    for left in np.arange(20) / 20:
        axis.plot([left, left + 0.05], [1, 1.05], color=GRAPHITE, linewidth=1.0)
        axis.plot([left, left + 0.05], [-0.05, 0], color=GRAPHITE, linewidth=1.0)
    arrow = {"arrowstyle": "->", "linewidth": 1.3, "color": GRAPHITE,
             "shrinkA": 0, "shrinkB": 0, "mutation_scale": 12}
    axis.annotate("", xy=(1.25, 0), xytext=(1, 0), arrowprops=arrow)
    axis.annotate("", xy=(0, 1.25), xytext=(0, 1), arrowprops=arrow)
    axis.text(1.29, 0, r"$x$", ha="left", va="center", fontsize=12)
    axis.text(0, 1.29, r"$y$", ha="center", va="bottom", fontsize=12)
    axis.text(-0.025, -0.025, r"$O$", ha="right", va="top", fontsize=12)
    axis.text(-0.10, 0.5, r"$T=T_0$", ha="right", va="center", fontsize=12)
    axis.text(1.10, 0.5, r"$T=T_1$", ha="left", va="center", fontsize=12)
    axis.text(0.5, 1.12, r"$\partial_y T=0$", ha="center", va="bottom", fontsize=12)
    axis.text(0.5, -0.12, r"$\partial_y T=0$", ha="center", va="top", fontsize=12)
    dimension_arrow = {"arrowstyle": "<->", "linewidth": 1.0, "color": GRAPHITE,
                       "shrinkA": 0, "shrinkB": 0, "mutation_scale": 11}
    for y in (0, 1):
        axis.plot([-0.52, -0.40], [y, y], color=GRAPHITE, linewidth=1.0)
    axis.annotate("", xy=(-0.46, 1), xytext=(-0.46, 0), arrowprops=dimension_arrow)
    axis.text(-0.52, 0.5, r"$L$", ha="right", va="center", fontsize=12)
    for x in (0, 1):
        axis.plot([x, x], [-0.41, -0.29], color=GRAPHITE, linewidth=1.0)
    axis.annotate("", xy=(1, -0.35), xytext=(0, -0.35), arrowprops=dimension_arrow)
    axis.text(0.5, -0.40, r"$L$", ha="center", va="top", fontsize=12)
    return figure


def _read_temporal_errors(
    path: Path,
) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]:
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing Figure 2 verification data: {path}. "
            "Run scripts/verify_fig2.py or scripts/figures.py first."
        )
    report = json.loads(path.read_text(encoding="utf-8"))
    parameters = report["parameters"]
    if parameters["Lambda"] != 2.0 or parameters["physical_step_seconds"] != 1:
        raise ValueError("Figure 2 requires Lambda = 2 and a physical time step of 1 second")
    if parameters["base_modes"] != 1024:
        raise ValueError("Figure 2 requires the manuscript's 1024-mode verification data")
    steps = report["all_60_steps_1024_modes"]
    times = np.arange(1, 61, dtype=float)
    errors = [np.array([steps[str(j)][scheme]["maximum_absolute_error"]
                       for j in range(1, 61)], dtype=float)
              for scheme in ("pade01", "pade23")]
    positions = [np.array([steps[str(j)][scheme]["xi"]
                          for j in range(1, 61)], dtype=float)
                 for scheme in ("pade01", "pade23")]
    if any(not np.all(np.isfinite(values)) or np.any(values <= 0) for values in errors):
        raise ValueError("Figure 2 error data must be finite and positive at all 60 steps")
    if any(not np.all(np.isfinite(values)) or np.any((values < 0) | (values > 1))
           for values in positions):
        raise ValueError("Figure 2 maximum locations must be finite and within [0, 1]")
    return times, errors[0], errors[1], positions[0], positions[1]


def _figure2(times: FloatArray, pade01: FloatArray, pade23: FloatArray) -> Figure:
    figure, (left, right) = _axes_pair()
    z = np.linspace(0, 20, 1001)
    r01 = 1.0 / (1.0 + z)
    r23 = (60.0 - 24.0 * z + 3.0 * z**2) / (60.0 + 36.0 * z + 9.0 * z**2 + z**3)
    left.semilogy(z, r23, color=GRAPHITE, label=r"$R_{[2/3]}$")
    left.semilogy(z, r01, color=RED, linestyle=(0, (5, 3)), label=r"$R_{[0/1]}$")
    left.semilogy(z, np.exp(-z), color=GREY, linestyle=(0, (1.3, 2.2)), label=r"$R_{\exp}$")
    left.set(xlabel=r"$z$", ylabel=r"$R(z)$", xlim=(0, 20), ylim=(0.01, 1))
    left.set_xticks([0, 5, 10, 15, 20])
    left.set_yticks([0.01, 0.1, 1], labels=["0.01", "0.1", "1"])
    left.yaxis.set_minor_locator(NullLocator())
    left.plot(15, 0.0625, "o", color=GRAPHITE, markersize=4)
    left.plot([15, 15], [0.055, 0.034], color=GRAPHITE, linewidth=0.7)
    left.text(15, 0.032, r"$z=15$", ha="center", va="top", fontsize=9.5)
    left.legend(loc="upper right", handlelength=2.6, borderaxespad=0.6)

    right.semilogy(times, pade23, color=GRAPHITE)
    right.semilogy(times, pade01, color=RED, linestyle=(0, (5, 3)))
    marked_times = np.array([1, 3, 5, 7, 10, 20, 30, 40, 50, 60])
    for values, colour in ((pade23, GRAPHITE), (pade01, RED)):
        right.plot(marked_times, values[marked_times - 1], "o", color=colour,
                   markersize=3.6, clip_on=False)
    right.set(xlabel=r"$t\; (\mathrm{s})$",
              ylabel=r"$\|\theta_R^j-\theta(\cdot,jh)\|_\infty$",
              xlim=(0, 60), ylim=(1e-13, 0.25))
    right.set_xticks([0, 10, 20, 30, 40, 50, 60])
    right.set_yticks([1e-1, 1e-3, 1e-5, 1e-7, 1e-9, 1e-11, 1e-13])
    right.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
    right.yaxis.set_minor_locator(NullLocator())
    right.text(41, 7e-4, r"$R_{[0/1]}$", color=RED, ha="center", va="bottom")
    right.text(37, 1e-9, r"$R_{[2/3]}$", color=GRAPHITE, ha="center", va="bottom")
    return figure


def _figure3_data() -> tuple[FloatArray, FloatArray, dict[str, Any]]:
    xi = np.arange(101, dtype=float) / 100.0
    profiles = np.column_stack((
        xi,
        temperature(xi, 10.0, 2.0, "constant_capacity"),
        temperature(xi, 10.0, 2.0, "constant_diffusivity"),
        steady_profile(xi, 2.0),
    ))
    gradations = np.arange(-40, 41, dtype=float) / 20.0
    times = np.column_stack((
        gradations,
        [heating_time(value, "constant_capacity") for value in gradations],
        [heating_time(value, "constant_diffusivity") for value in gradations],
    ))
    quarter = profiles[25]
    actual = np.array([quarter[1], quarter[2], times[-1, 1], times[0, 1],
                       times[-1, 2], times[0, 2], times[40, 1], times[40, 2]])
    expected = np.array([0.409332827280650, 0.191290667696711,
                         10.0168574432133, 78.6586271791648,
                         25.5002101267172, 25.5002101267172,
                         27.5651025842160, 27.5651025842160])
    if not np.allclose(actual, expected, rtol=0, atol=5e-9):
        raise ArithmeticError("A Figure 3 benchmark value failed its numerical check")
    symmetry_error = float(np.max(np.abs(times[:, 2] - times[::-1, 2])))
    if symmetry_error > 5e-10:
        raise ArithmeticError("The constant-diffusivity heating times failed gradation symmetry")
    checks = {
        "benchmark_values_passed": True,
        "quarter_plate_at_10_seconds": {
            "constant_capacity": float(quarter[1]),
            "constant_diffusivity": float(quarter[2]),
            "steady": float(quarter[3]),
            "constant_capacity_fraction_of_steady": float(quarter[1] / quarter[3]),
            "constant_diffusivity_fraction_of_steady": float(quarter[2] / quarter[3]),
        },
        "t90_seconds": {
            "constant_capacity_at_Lambda_minus2": float(times[0, 1]),
            "constant_capacity_at_Lambda_plus2": float(times[-1, 1]),
            "constant_diffusivity_at_Lambda_minus2": float(times[0, 2]),
            "constant_diffusivity_at_Lambda_plus2": float(times[-1, 2]),
            "homogeneous": float(times[40, 1]),
            "constant_capacity_minus2_to_plus2_ratio": float(times[0, 1] / times[-1, 1]),
        },
        "maximum_constant_diffusivity_symmetry_error_s": symmetry_error,
        "homogeneous_models_identical": bool(times[40, 1] == times[40, 2]),
    }
    return profiles, times, checks


def _figure3(profiles: FloatArray, times: FloatArray) -> Figure:
    figure, (left, right) = _axes_pair()
    left.plot(profiles[:, 0], profiles[:, 1], color=GRAPHITE, label=r"$m=1$")
    left.plot(profiles[:, 0], profiles[:, 2], color=RED, linestyle=(0, (5, 3)), label=r"$m=p$")
    left.plot(profiles[:, 0], profiles[:, 3], color=GREY, linestyle=(0, (1.3, 2.2)), label=r"$S$")
    left.set(xlabel=r"$\xi$", ylabel=r"$\theta$", xlim=(0, 1), ylim=(0, 1))
    left.set_xticks([0, 0.25, 0.5, 0.75, 1])
    left.set_yticks(np.arange(6) / 5.0)
    left.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    left.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    left.legend(loc="upper left", handlelength=2.5, borderaxespad=0.6)
    left.plot(0.25, profiles[25, 1], "o", color=GRAPHITE, markersize=4.2)
    left.plot(0.25, profiles[25, 2], "o", color=RED, markersize=4.2)
    left.text(0.235, 0.436, f"{profiles[25, 1]:.4f}", ha="right", va="bottom", color=GRAPHITE)
    left.text(0.27, 0.185, f"{profiles[25, 2]:.4f}", ha="left", va="top", color=RED)

    right.plot(times[:, 0], times[:, 1], color=GRAPHITE, label=r"$m=1$")
    right.plot(times[:, 0], times[:, 2], color=RED, linestyle=(0, (5, 3)), label=r"$m=p$")
    right.set(xlabel=r"$\Lambda$", ylabel=r"$t_{90}\; (\mathrm{s})$",
              xlim=(-2, 2), ylim=(10, 80))
    right.set_xticks([-2, -1, 0, 1, 2])
    right.set_yticks(np.arange(10, 81, 10))
    right.legend(loc="upper right", handlelength=2.6, borderaxespad=0.6)
    for column, colour in ((1, GRAPHITE), (2, RED)):
        right.plot(times[[0, -1], 0], times[[0, -1], column], "o", color=colour,
                   markersize=4.2, clip_on=False)
    right.plot(0, times[40, 1], "o", color=GRAPHITE, markersize=4.2)
    right.text(-1.76, 78.2, f"{times[0, 1]:.2f}", ha="left", va="top", color=GRAPHITE)
    right.text(1.94, 15.6, f"{times[-1, 1]:.2f}", ha="right", va="bottom", color=GRAPHITE)
    right.text(-1.94, 27.4, f"{times[0, 2]:.2f}", ha="left", va="bottom", color=RED)
    right.text(1.94, 27.4, f"{times[-1, 2]:.2f}", ha="right", va="bottom", color=RED)
    right.text(0.03, 29.3, f"{times[40, 1]:.2f}", ha="left", va="bottom", color=GRAPHITE)
    return figure


def generate_figures(output_dir: Path) -> dict[str, Any]:
    """Write figures 1--3, CSV data for Figures 2b and 3, and check results.

    The caller must first provide ``verification_fig2.json`` in ``output_dir``.
    ``scripts/figures.py`` can invoke the verification script automatically.
    Data values are written at full double precision; manuscript annotations
    retain their reported precision. The Figure 2b CSV contains the exact
    errors used for plotting and their maximum locations from the same JSON.
    The returned dictionary is JSON serialisable, with filenames relative to
    ``output_dir`` so that reports remain portable between machines.
    """
    output_dir = Path(output_dir).resolve()
    verification_path = output_dir / "verification_fig2.json"
    temporal_times, pade01, pade23, xi01, xi23 = _read_temporal_errors(verification_path)
    profiles, times, checks = _figure3_data()
    output_dir.mkdir(parents=True, exist_ok=True)
    errors_path = output_dir / "figure2_max_errors.csv"
    profile_path = output_dir / "figure3_profiles.csv"
    times_path = output_dir / "figure3_t90.csv"
    np.savetxt(
        errors_path, np.column_stack((temporal_times, pade01, pade23, xi01, xi23)),
        delimiter=",", fmt="%.17g", comments="",
        header="time_seconds,pade01,pade23,xi_pade01,xi_pade23",
    )
    np.savetxt(
        profile_path, profiles, delimiter=",", fmt="%.17g", comments="",
        header="xi,theta_constant_capacity,theta_constant_diffusivity,theta_steady",
    )
    np.savetxt(
        times_path, times, delimiter=",", fmt="%.17g", comments="",
        header="Lambda,t90_constant_capacity_s,t90_constant_diffusivity_s",
    )
    files = {
        "figure2_max_errors_csv": errors_path.name,
        "figure3_profiles_csv": profile_path.name,
        "figure3_t90_csv": times_path.name,
    }
    with plt.rc_context(_STYLE):
        files.update(_save_figure(_figure1(), output_dir, 1))
        files.update(_save_figure(_figure2(temporal_times, pade01, pade23), output_dir, 2))
        files.update(_save_figure(_figure3(profiles, times), output_dir, 3))
    return {
        "files": files,
        "figure2_verification_json": verification_path.name,
        "parameters": {
            "length_m": DEFAULT_PARAMETERS.length_m,
            "cold_edge_diffusivity_m2_s": DEFAULT_PARAMETERS.cold_edge_diffusivity_m2_s,
            "time_scale_seconds": DEFAULT_PARAMETERS.time_scale_seconds,
            "figure3_modes": DEFAULT_MODES,
            "profile_time_seconds": 10.0,
            "profile_Lambda": 2.0,
            "profile_spatial_points": len(profiles),
            "t90_spatial_coordinate": 0.25,
            "t90_fraction_of_steady": 0.9,
            "t90_gradation_points": len(times),
            "t90_gradation_step": 0.05,
        },
        "checks": checks,
    }
