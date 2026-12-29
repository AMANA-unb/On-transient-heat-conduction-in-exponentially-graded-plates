# Reproduction report

**Overall result: PASS**

Manuscript: On transient heat conduction in exponentially graded plates

Reference snapshot: 2026-12-28.

Completed in 19.30 seconds. Git commit: `not in a Git checkout`.

## Checks

| Check | Result | Observed | Acceptance criterion |
|---|---|---|---|
| Table 1 calculation | PASS | 18 temperatures and 12 errors reproduced | All reported temperatures and errors agree after the prescribed rounding |
| Table 1 mode counts | PASS | {'pade01': 18, 'exact': 4, 'pade23': 32} | Maximum retained counts: Euler 18; exact 4; Padé [2/3] 32 |
| Table 1 against archived manuscript data | PASS | All seven rows agree | Four decimal places; errors to three significant figures |
| Finite volumes versus 40-digit spectrum | PASS | maximum absolute difference 1.620787991e-09 | 18 temperatures; difference below 1.7e-9 |
| Finite-volume display agreement | PASS | 18/18 match | All 18 temperatures match to eight decimal places |
| Figure 2 modal convergence | PASS | 512, 1024 and 2048 modes at 1, 10 and 60 s | Three significant figures unchanged for both propagators |
| Figure 2 archived plot data | PASS | All 120 values agree with stored rounding | Half a unit in the last stored digit; direct 60-digit value at 17 s |
| Figure 3 profiles | PASS | 101 positions; maximum difference 4.9894e-10 | Stored nine-decimal values agree within rounding and 1e-12 floating-point allowance |
| Figure 3 heating-time curves | PASS | 81 gradations; maximum difference 4.9793e-10 s | Stored nine-decimal values agree within rounding and 1e-12 floating-point allowance |
| Constant-diffusivity sign symmetry | PASS | maximum absolute normalised difference 1.1671e-15 | theta/S unchanged under Lambda -> -Lambda at sampled positions and times |
| Homogeneous limit | PASS | maximum difference 0 | Both models coincide at Lambda=0 |

## Interpretation

The Table 1 calculation uses 40 decimal digits and a uniform modal-tail target of 1e-18. These are working precision and a truncation bound, not a claim of 40 certified digits. The finite-volume comparison independently checks temperatures; it does not resolve the much smaller Padé relative errors. Figure 2 contains numerically estimated spatial maxima, with the stated grid refinement and mode-count comparison.

A successful run reproduces the checks listed above. It does not replace the scientific review in `docs/REVIEW_COUTINHO.md`.

## Environment

- python: `3.12.16`
- platform: `Linux-6.18.64-x86_64-with-glibc2.41`
- numpy: `2.3.5`
- scipy: `1.17.0`
- mpmath: `1.3.0`
- matplotlib: `3.10.8`

## Detailed records

- `table1.json`: numerical values, retained modes and tail bounds.
- `verification_fv.json`: finite-volume temperatures and matrix-tail bounds.
- `verification_fig2.json`: all 120 maxima, mode comparisons and the 17 s high-precision check.
- `figure2_max_errors.csv`: the 60 time steps, both maximum-error estimates and their spatial locations.
- `figure3_profiles.csv` and `figure3_t90.csv`: recomputed Figure 3 data.
- `constant_diffusivity_samples.csv`: the other storage model at the six sampling times.
- `verification_report.json`: these checks, detailed comparison records and source hashes.
