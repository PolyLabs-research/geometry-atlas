# The ladder, stage 6: the order problem. Report

2026-12-14. Michael: "1,2 then 3"; this is option 3.

- Predictions: docs/symmetry/ladder6-predictions.md, commit 3b569fb, before any stage-6 code ran.
  - A six-shape trial of the machinery was run after registration. Its outputs were deleted, and the predictions were not changed.
- Script: scripts/ladder6_data.py, 11 minutes on two cores under the heat guard.
- Data:
  - data/symmetry/ladder6_reps.parquet: one row per shape and representation present;
  - ladder6_shapes.parquet: one row per shape, with Kendall τ for each yardstick;
  - ladder6_checks.json;
  - ladder6_run.log.

## Result: 2 of 3 held

| | Check | Result |
|---|---|---|
| O1 | the coordinate representation has reflection Casimir h, and none is smaller | **held** in all 15 groups |
| O2 | trace formula = mean eigenvalue of every representation (control) | held, 0 failures |
| O3 | rung 2 has the smallest edge Casimir among the representations present | **failed** in 93 of 261 shapes |

**O1 in detail.** The Casimir Σ_t (1 − χ(t)/χ(1)) of the coordinate representation is h in every group, and no nontrivial
representation found is smaller.
- Ties do occur: the sign-change character in type B, and the Galois-twin reflection representation in H3 and H4.
- The pools of representations are complete for B3, H3, A4, A5 and B5. In the other groups O1 is checked on the representations
  that occur as eigenspaces somewhere in the catalogue (4 to 44 per group).

## The order of the rungs (read)

How well each yardstick orders a shape's representations by their lowest frequency (Kendall τ, over the 266 shapes):

| yardstick | median τ | mean τ | best in (ties shared) |
|---|---|---|---|
| **lowest copy layer (polynomial degree on the corners)** | **0.977** | 0.954 | **220** |
| trace-formula mean frequency | 0.879 | 0.876 | 92 |
| edge Casimir (reflections of the edge classes) | 0.860 | 0.826 | 51 |
| full reflection Casimir | 0.839 | 0.790 | 44 |

- Polynomial degree orders the representations exactly (τ = 1) in 46 percent of shapes and with τ ≥ 0.9 in 84 percent. Its worst
  case is 0.61. So the order of the rungs is, to a good approximation, the order of polynomial degree, as on the sphere. The
  exceptions are the blends and inversions of stages 1 and 2.
- The trace formula gives each representation's mean frequency exactly. In the 38 shapes where every representation occurs once,
  it gives the exact order (τ = 1 in all 38).
- The Casimirs depend only on the group, not on the shape. They cannot tell a representation from its Galois twin, since
  reflections have the same trace in both, while the Laplacian can.

**Where the Casimir rule for rung 2 (O3) holds and fails:**

| type | A3–A7 | E6 | D5, D6 | B3–B6 | F4 | H3 | H4 |
|---|---|---|---|---|---|---|---|
| failures / shapes | **0 / 107** | **0 / 21** | 10 / 20 | 58 / 87 | 8 / 9 | 7 / 7 | 10 / 10 |

- **In types A and E6 the rule never fails, in 128 shapes.** There, rung 2 is always the representation of smallest reflection
  Casimir among those present.
  - In type A the Casimir is the content sum of the partition, which increases with dominance order. So rung 2 is the most dominant
    partition present after the trivial and coordinate ones.
  - This is the flavour of Aldous's spectral-gap theorem for the interchange process (proved by Caputo, Liggett and Richthammer).
    Theorem A is the Coxeter-group analogue of its rung-1 statement.
- **In H3 and H4 the rule always fails**, because the Galois twins tie with V in Casimir but vibrate near the top.
- **In types B and F4**, where there are two lengths of reflection, it fails often.
- **Type D** fails half the time. The cause was not examined.

## What it means

Polynomial degree on the corners is the dominant ordering principle, just as harmonic degree orders the sphere's vibrations. The
group alone (through Casimirs) orders them well only in types A and E6, and it fails systematically where Galois twins or two
reflection lengths exist.

Two possible next steps:
- A Funk–Hecke-type estimate: frequency of degree k ≈ deg·(1 − G_k(α)/G_k(1)), exact for the designs of stage 1's L4, with error
  controlled by design strength. That would explain why degree order dominates and when it breaks.
- In type A, test monotonicity in dominance order in full.

## Reproduce

    OMP_NUM_THREADS=2 uv run python scripts/ladder6_data.py     # about 11 minutes on two cores
