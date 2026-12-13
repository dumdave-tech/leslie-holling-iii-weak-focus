# Reproduction scripts: weak-focus order in the Leslie–Gower–Holling III model, case B

These scripts prove Theorems A, B and C of the accompanying note (`NOTE.md`) with exact arithmetic.

## Requirements

- Python 3 with `sympy`, `mpmath` and `python-flint` (version 0.9).
- Run everything with `./run_all.sh`. To use a particular interpreter, set it with `PY=/path/to/python ./run_all.sh`.
- The full run takes about 25 minutes on a laptop. Most of that is `s12_lagrange.py`.

## Scripts and what each checks

| Script | Purpose |
|---|---|
| `s1_genL2.py` | Generic focal values L₁, L₂ for x′ = −y + f, y′ = x + g (f, g of degree 2–5), from the complex normal-form recursion. |
| `s2_taylor.py` | Exact Taylor coefficients of the polynomial model at E₁ = (1,1), in Vieta coordinates (x₂, x₃, K). |
| `s3_exactV.py` | Exact numerators of V₃ and V₅ and their factorisations. Writes the polynomials N (68 terms) and M (863 terms). |
| `s4_project_x2.py` | Eliminates x₂ (lc, discriminant, resultants with D₁ and T, boundary values). |
| `s5_project_x3.py` | Projects to x₃ and isolates the breakpoints with arb balls. |
| `s6_cells_AB.py low` / `high` | Exact check of every full-dimensional cell for Theorems A and B (Sturm counts over ℚ). |
| `s7_crit.py`, `s8_crit_golden.py` | The system N = ∇N = 0 has no real solution in either region, so N has no singular points and no interior zero-maxima there. |
| `s9_resNM.py`, `s10_project_C.py` | Res_{x₂}(N, M) and the projection set for Theorem C. |
| `s11_cells_C.py` | M < 0 at every root of N in the admissible x₂-interval, one exact sample per cell. |
| `s12_lagrange.py` – `s14_lagrange_deg16.py` | Constrained maxima of M on {N = 0}: none lie in the region. |
| `s15_checks.py` | The L₂ formula on a test system (V₅ = −2), plus the sign of every factor of the V₃ and V₅ numerators. |
| `s16_lc_check.py` | Where lc_{x₂}(N) vanishes (it is a cell boundary in the projection). |

## Expected key output

- s6 low: `cells checked 355, admissible 242, failures 0`.
- s6 high: `cells checked 809, admissible 809, failures 0`.
- s11: `cells 557 … roots of N checked 27, failures 0`.
- s12: real x₃-candidates only at −1, 0 and 1. The degree-16 factor has no real roots (s14).

## AI use

The scripts and the note were written by Claude (an AI model by Anthropic), working with David McAll. Gemini acted as a reviewer and suggested the projection order and the critical-point arguments.
