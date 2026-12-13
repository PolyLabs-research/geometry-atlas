# Stop 4 report: series and summability

2026-12-10. Predictions: docs/stop-04-predictions.md (commit 79846d5; amendment 1 at f6191be, before its run).
Verdicts: data/summability/judge.json and judge_amendment1.json. Sources: docs/sources.md rows 70 to 80.

This stop was kept small on purpose. Its link to stop 3 is thin.

## Result

6 of 7 predictions held as registered. S2 failed on one row of 30. A follow-up (S2b), registered
after that failure and before its own run, held.

| | Prediction | Result |
|---|---|---|
| S0 | Harmonic dimensions equal stop 3's | held (28 rows) |
| S1 | Partial sums: norm grows like N^((n-1)/2); on the circle each doubling adds 0.2809 | held (exponents 0.511, 0.991, 1.480, 1.968, 2.452; circle adds 0.2794 to 0.2805) |
| S2 | Cesaro averages: exponent max((n-1)/2 - delta, 0); logarithmic at the critical index | FAILED on one row: 6-sphere at the critical index (doublings added 0.101, 0.118, 0.130; my test allowed a spread of 25%) |
| S2b | (amendment) At N = 1024 and 2048 the amounts added level off on every sphere | held (6-sphere: 0.137, 0.141) |
| S3 | Kernel of order n never negative; order n-1 sometimes negative | held on all six spheres |
| S4 | Gibbs overshoot to 1.08949 on the circle and the 2-sphere | held (1.08967 on both at N = 512) |
| S5 | Error at the centre of the cap has size N^((n-3)/2) | held (fitted -0.988, -0.490, -0.000, +0.496, +0.986, +1.503) |
| S6 | Heat kernel non-negative with mass 1 | held |

What S5 says in plain terms: on the circle and the 2-sphere the partial sums settle at the centre
of the cap; on the 3-sphere (the group SU(2), so this is the character expansion of stop 3) they
oscillate for ever without settling; from dimension 4 the oscillation grows.

Not predicted, seen in the data:
- The point opposite the centre behaves the same way, with the same exponents (-0.979 to +1.491).
- The overshoot near the jump tends to about 1.0897 on all six spheres at N = 512, not only the first two.
- Averaging of order n keeps the cap's expansion inside 0 to 1 on every sphere, as a non-negative kernel must.

## What was built (data/summability/)

- kernels: 186 rows (sphere, order delta, N: norm, smallest value, mass). kernels_critical_extended: 12 more rows for the amendment.
- fits: 31 fitted growth exponents.
- cap_centre: 6,150 rows, the partial sums at the centre and opposite it for N up to 1024.
- cap_summary, heat, harmonic_dimensions_used.

## Limits

1. Floating point only, and every law is read from a fit over a finite range of N. The S2 failure
   shows the risk: N = 512 was too early for the 6-sphere.
2. One test function (a cap of radius pi/3), and spheres 1 to 6 only.
3. Four of the laws tested have no source yet (rows 75, 77, 79, 80 of docs/sources.md).
4. Area 40 is much wider (sequence spaces, Tauberian theorems, the catalogue of summability methods).
   This covers only the part that touches groups.

## Reproduce

    uv run python -m atlas.stop04.build            # about 20 s, needs data/harmonic
    uv run python -m atlas.stop04.judge
    uv run python -m atlas.stop04.critical_extend  # the amendment
