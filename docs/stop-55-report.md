# Stop 55 report: integral transforms, operational calculus

2026-12-12. Predictions: docs/stop-55-predictions.md (commit 023a359, before any code). No amendment.
Verdicts: data/transforms/judge.json. Sources: docs/sources.md rows 1096 to 1111.

## Result

5 of 6 held. T1 FAILED and is kept, on its back-projection clause (imprecision 45). The chord integrals equal the
polygons' areas to 4e-13 and the mean widths equal perimeter / pi to 5e-5, as predicted, and the reconstruction is within
0.025 of 1 inside every polygon. But outside, the grid I registered reaches corners at radius 1.56, beyond the detector's
half-width 1.25, and 360 views are too few to keep the streaks of filtered back-projection away beyond radius 1: errors
there reached 0.71 (triangle), 0.34 (square), 0.30 (hexagon) against 0.05. Inside the unit disk, outside the polygons,
they stay below 0.03; with four times the views (a diagnostic, not registered) the triangle's worst falls to 0.19. Not
amended, as I have seen these numbers.

Two slips in my code, fixed before the judge: my chord routine divided by almost zero on edges lying almost along the
cutting line, so the first build's sinogram had a chord of 3.46 in a triangle whose sides are 1.73, and its integrals
were off by 1.3 (those tables are kept in data/transforms/first_run_buggy_chords/); and the inverse Abel step crashed on
0/0 at s = r = 0. The judged tables are from the build after both fixes.

| | Prediction | Result |
|---|---|---|
| T1 | Polygon Radon: integrals = area, mean width = perimeter / pi; back-projection within 0.05 inside and outside | FAILED (19) |
| T2 | Abel pairs and the inverse Abel transform | held (4) |
| T3 | Laplace inversion by the fixed Talbot contour, 20 cases | held (20) |
| T4 | Mellin: Gamma; zeta(2), zeta(3), zeta(4), zeta(6), zeta(-1), zeta(1/2) from the theta function | held (10) |
| T5 | Hilbert transforms and Kramers-Kronig | held (8) |
| T6 | Shadows of stop 1's solids: hull = face formula; mean shadow = surface / 4 (Cauchy) | held (16) |

What each check is worth. T2 to 1e-14 and better. T3: Talbot with only 20 nodes in double precision gives 3e-12, far
inside the 1e-7 allowed. T4 goes past the pole of zeta to -1/12 and to zeta(1/2) = -1.46035450881 through stop 54's theta
of Z, to 1e-16. T5 to 1e-15. T6: 320,000 shadows, each equal to the face formula to 4e-14; the mean shadows sit within 2.4
standard errors of a quarter of the surface areas computed from stop 1's face types.

## What was built (data/transforms/)

- radon_polygons (16), back_projection (3), abel (4), talbot (20), mellin_zeta (10), hilbert (7), shadows (16);
  build_log.json; first_run_buggy_chords/ (the first build's two tables, wrong, kept for the record).

## The pieces, in plain terms

- A CT scanner measures how much material each straight ray crosses (the Radon transform) and rebuilds the picture by
  filtering and smearing the measurements back (back-projection). On stop 1's polygons the rebuilt picture is right inside,
  but my setup was too coarse for the region far from the object.
- Every convex shape's widths average to its perimeter over pi; every convex solid's shadows average to a quarter of its
  surface area (Cauchy). Both hold for stop 1's polygons and solids.
- The Abel transform is the projection of a round object; a disk projects to a semicircle-shaped profile, a Gaussian to a
  Gaussian.
- A Laplace transform can be undone numerically by walking a curved path in the complex plane (Talbot); 20 steps suffice.
- Riemann's route to the zeta function starts from the theta function of the whole numbers (stop 54) and continues past
  the pole: it gives zeta(-1) = -1/12.
- The Hilbert transform turns cosines into sines; for a physical response that cannot precede its cause, it links the
  absorbed and the reactive parts (Kramers and Kronig).

## Joins to earlier stops

- Stop 1's polygons and solids (with their face types); stop 54's theta function of Z; stop 44's mean widths (solids)
  and stop 25's faces in spirit.

## Not predicted, read from the data

- The back-projected images integrate to 1.1% to 3% more than the true areas, from the outside artifacts.
- Talbot's worst cases are at t = 5 (3e-12): the factor exp(rt) = exp(8) costs about four digits.

## Limits

1. Back-projection only for three polygons and one setup (the failing one).
2. Abel and Hilbert pairs are smooth or simple; no discontinuous Laplace examples (where Talbot is known to fail).
3. Zeta only at six points.
4. Not found in a source (rows 1096, 1097, 1100, 1102, 1104, 1105, 1108, 1110, 1111): mostly standard pairs and identities,
   each covered by computation to 1e-12 or better.

## Reproduce

    uv run python -m atlas.stop55.build   # about 20 seconds; needs the data of stop 1
    uv run python -m atlas.stop55.judge
