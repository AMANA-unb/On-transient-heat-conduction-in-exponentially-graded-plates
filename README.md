# On transient heat conduction in exponentially graded plates

Reproducibility code for the manuscript by **Vinícius Coutinho da Silva** and
**André von Borries Lopes**, Universidade de Brasília.

The package calculates the transient temperature in an exponentially graded
plate under two heat-storage assumptions: constant volumetric heat capacity
and constant thermal diffusivity. It reproduces Table 1 and Figures 1–3, retains
the numerical data before display rounding, and runs an independent
finite-volume check.

## Reproduce the results

The reference environment is **Python 3.12.16**, with the versions pinned in
`requirements.txt`. Start in the directory containing this README:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py --check
```

On Windows, activate the environment with `.venv\Scripts\Activate.ps1` in
PowerShell. Once the dependencies are installed, the calculation needs no
network connection, external solver, LaTeX installation or access credentials.

The command recalculates the spectrum, the finite-volume comparison, all
60 error-curve time steps, the temperature profiles and the heating-time
curves. It writes the plots and reports into `output/`. `--check` returns a
non-zero exit status if a numerical comparison fails. An unexpected execution
error also returns a non-zero status.

To preserve the supplied output while making an independent run:

```bash
python reproduce.py --output-dir output_local --check
```

Read `output_local/verification_report.md` first. The JSON report records the
environment, the individual checks, the source-file hashes and the Git commit
when run from a Git checkout. Running in the default directory replaces the
generated files there; it never changes the reference data in `data/reference/`.

## What is reproduced

| Result | Generated files | Calculation |
|---|---|---|
| Table 1 | `table1_full_precision.csv`, `table1.json`, `table1.tex` | Constant-capacity Bessel spectrum, three propagators, 40-digit arithmetic, minimum mode counts from the stated tail bound |
| Independent temperature check | `verification_fv.json` | 8192 finite-volume intervals and the 64 lowest matrix modes, with the same three time propagators |
| Figure 1 | `figure1.pdf`, `figure1.png` | Plate geometry and boundary conditions |
| Figure 2 | `figure2.pdf`, `figure2.png`, `figure2_max_errors.csv`, `verification_fig2.json` | Amplification factors and estimated maximum spatial errors at every time step, including their spatial locations |
| Figure 3 | `figure3.pdf`, `figure3.png`, `figure3_profiles.csv`, `figure3_t90.csv` | Both storage models, 101 spatial samples and 81 gradation values |
| Other-model sampling times | `constant_diffusivity_samples.csv` | Recomputed constant-diffusivity temperatures at 10, 20, …, 60 seconds |
| Reproduction report | `verification_report.md`, `verification_report.json` | Comparisons with the archived manuscript data, independent checks and provenance |

Every filename in this table is relative to the selected output directory.
The PDF plots are vector graphics; PNG plots are exported at 300 dpi. They
reproduce the scientific content and line-style roles of the manuscript's
PGFPlots figures, using Matplotlib for a self-contained Python workflow.

The default run checks all 18 transient temperatures and all 12 printed
relative errors, the maximum retained mode counts, the independent
finite-volume results, all 120 stored Figure 2 values, the Figure 3 data,
the homogeneous limit and the constant-diffusivity sign symmetry. Figure 2
also compares 512, 1024 and 2048 modes at 1, 10 and 60 seconds.

## Physical problem

The conductivity is `k(x) = k0 exp(lambda x)`. The cold and heated edges have
normalised temperatures zero and one; the horizontal edges are insulated.
The plate initially has zero normalised interior temperature. The solution
is independent of the transverse coordinate.

The dimensionless coordinate, time and gradation are `xi = x/L`,
`tau = a0 t/L²` and `Lambda = lambda L`. The equation is

\[
m\,\partial_\tau\theta=\partial_\xi(p\,\partial_\xi\theta),
\qquad p=e^{\Lambda\xi},
\]

with `m = 1` for constant volumetric heat capacity and `m = p` for constant
diffusivity. Both models share the steady profile, but generally have
different transient temperatures.

| Benchmark parameter | Value |
|---|---:|
| Plate side length, L | 0.04 m |
| Cold-edge conductivity, k0 | 17 W m⁻¹ K⁻¹ |
| Cold-edge diffusivity, a0 | 1.7 × 10⁻⁵ m² s⁻¹ |
| Derived cold-edge volumetric capacity, C0 | 1.0 × 10⁶ J m⁻³ K⁻¹ |
| Table 1 dimensional gradation, lambda | 50 m⁻¹ |
| Table 1 dimensionless gradation, Lambda | 2 |
| Observation coordinate, xi | 1/4 |
| Physical time step | 1 s |
| Dimensionless time step | 17/1600 |

The time step is adopted from the homogeneous-plate case reported by Wang
and co-authors. Applying backward Euler to the continuous spatial operator
reproduces the six reported graded-plate temperatures to four decimal places.
This comparison does not reproduce Wang's full spatial discretisation.

## Precision and scope

Table 1 uses **40 working decimal digits** and a uniform spectral-tail target
of **1e-18**. Temperatures are displayed to four decimal places; relative
percentage errors are calculated before rounding and displayed to three
significant figures. The maximum retained counts are 18 for backward Euler,
32 for Padé [2/3] and 4 for the exponential propagator.

The CSV and JSON preserve the computed numerical strings. The working
precision does not certify 40 correct digits; the reported tail bounds do
not include arithmetic or root-finding errors. Import these columns as text
if opening them in spreadsheet software that would otherwise discard digits.

The finite-volume calculation checks the 18 sampled temperatures to eight
decimal places and against the manuscript's absolute-difference criterion
of 1.7e-9. It does not independently resolve the much smaller Padé percentage
errors. Figure 2's spatial maxima are numerical estimates, with local
optimisation and mode-count checks, rather than certified continuous suprema.

The Figure 3 solver is verified for `-2 <= Lambda <= 2`; its default is 128
modes. At very early positive times, convergence of a user-selected
truncation must be assessed separately. The exact initial values are
implemented explicitly, with the hot edge assigned its post-step value.

For derivations and the complete numerical protocol, see
[docs/NUMERICAL_METHODS.md](docs/NUMERICAL_METHODS.md). The review checklist
for Coutinho is [docs/REVIEW_COUTINHO.md](docs/REVIEW_COUTINHO.md).

## Organisation and individual commands

| Location | Purpose |
|---|---|
| `reproduce.py` | Complete reproduction and report |
| `src/graded_plate/high_precision.py` | Arbitrary-precision constant-capacity spectrum and Table 1 |
| `src/graded_plate/spectral.py` | Double-precision spectra, temperature profiles and heating times |
| `src/graded_plate/plots.py` | Figure generation |
| `scripts/` | Command-line entry points and independent numerical checks |
| `data/reference/` | Frozen manuscript data used only for comparison |
| `output/` | Supplied output and default destination for a new run |
| `docs/` | Numerical-method documentation and review checklist |

The components can also be run independently:

```bash
python scripts/table1.py --output-dir output_local
python scripts/verify_finite_volume.py --output output_local/verification_fv.json
python scripts/verify_fig2.py --output output_local/verification_fig2.json
python scripts/figures.py --output-dir output_local
```

The figure command calculates the Figure 2 verification data if they are
absent. The complete command always recalculates them.

## Data provenance and attribution

The reference snapshot is the authors' manuscript of **28 December 2026**.
Its source fingerprints and extraction notes are recorded in
`data/reference/provenance.json`.

The four-decimal Wang temperatures are the literature benchmarks transcribed
in the manuscript. The values attributed to Sladek are **graphical estimates
reported by Wang**, not raw output from Sladek's solver. The reference CSVs
keep these literature values separate from the newly calculated temperatures.
No solver is tuned to the reference values.

Wang, H., Qin, Q.-H. and Kang, Y.-L. (2006). *A meshless model for transient
heat conduction in functionally graded materials*. Computational Mechanics
38, 51–60. [doi:10.1007/s00466-005-0720-3](https://doi.org/10.1007/s00466-005-0720-3).

Sladek, J., Sladek, V. and Zhang, C. (2003). *Transient heat conduction analysis
in functionally graded materials by the meshless local boundary integral
equation method*. Computational Materials Science 28, 494–504.

Sugano, Y., Kanno, T. and Chiba, R. (2003). *Stochastic analysis of thermoelastic
problems in a nonhomogeneous plate with random thermal and mechanical
properties*. Proceedings of the 78th Annual Meeting of the JSME Kansai Branch,
2–49–2–50. [doi:10.1299/jsmekansai.2003.78._2-49_](https://doi.org/10.1299/jsmekansai.2003.78._2-49_).
Their unperturbed problem supplies the relevant antecedent for constant
volumetric heat capacity, as acknowledged in the manuscript.

The constant-diffusivity samples in `output/` are newly computed values.
They are not presented as an independently transcribed Cao dataset.

## Citation and release status

Author information is provided in `CITATION.cff`. This package accompanies a
manuscript under preparation and is ready for author review. It has no
assigned software DOI or archival release. When citing a repository checkout,
record its actual URL and commit; update the metadata when a citable release
is prepared.

The code is supplied under the MIT licence in `LICENSE`. Bibliographic
attributions and the provenance of third-party numerical benchmarks remain
applicable. The MIT licence does not relicense third-party benchmark values.
