# The ladder, stage 3: the late copies and Springer theory. Report

2026-12-14. Michael: "Agree go".

- Predictions: docs/symmetry/ladder3-predictions.md, commit 822321e, registered before any stage-3 code ran.
- Script: scripts/ladder3_data.py, 6 minutes on two cores under the heat guard.
- Data:
  - data/symmetry/ladder3_shapes.parquet, one row per shape (155);
  - ladder3_layers.parquet, one row per shape and representation (1,459): observed and predicted copies per layer;
  - ladder3_checks.json;
  - ladder3_run.log.

## Result: 2 of 2 held

| | Check | Result |
|---|---|---|
| K1 | (a) Molien fake degrees = K̃_{λ,(1ⁿ)} for all 99 representations of S4–S9; (b) totals = Kostka numbers; (c) layers and corners = stage 1 (control) | held; worst rounding 9·10⁻¹⁶ |
| K2 | in every type-A shape, λ occurs in layer k exactly [q^k] K̃_{λμ}(q) times (Garsia–Procesi) | **held**: 155 of 155 shapes, 1,459 of 1,459 (shape, λ) pairs, every layer |

So every one of stage 2's 124 type-A late copies is predicted exactly. So are the 43 A8 shapes that stage 2 could not reach.

## What it means

**The theorem behind K2.**
- Take a type-A polytope (a Wythoffian polytope of S_n). Grade the functions on its corners by polynomial degree.
- The result is the cohomology ring of a Springer fibre, R_μ. Here μ is the partition of the base corner's repeated coordinates,
  and the theorem is Garsia–Procesi's, building on Tanisaki and De Concini–Procesi.
- So where each representation can vibrate is decided by Springer theory: λ occurs in layer k as often as q^k occurs in the
  cocharge Kostka–Foulkes polynomial K̃_{λμ}(q).
- Stage 2's "first fake degrees" rule is the special case μ = (1ⁿ), the coinvariant algebra. It also holds whenever K̃_{λμ}
  happens to be the first part of the fake-degree polynomial.

**When copies come late (combinatorics, all partitions up to n = 9):**

| n | 2–5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|
| late (λ, μ) pairs / pairs with λ present | 0 | 3 / 64 | 23 / 116 | 79 / 238 | 197 / 430 |

- The first late copies are at n = 6, all for μ = (2,1,1,1,1): an orbit with exactly one repeated pair of coordinates.
- Three representations come late there, for example λ = (4,1,1): copies at layers 3, 4, 5, 5, 6, 7 instead of 3, 4, 5, 5, 6, 6.
- No simpler rule emerged. Late pairs include hooks and partitions with parts of size at most 2. The charge statistic is the rule.

**The coordinate representation.** In type A it is λ = (n−1, 1), and the data give K̃_{(n−1,1),μ}(q) = q + q² + … + q^{ℓ(μ)−1}
in every shape, that is, copies at degrees 1 to |R|. That is stage 1's exponent law (A_{n−1} has exponents 1 to n−1). So in type A
the general-position step of the exponent law follows from Garsia–Procesi, provided that formula holds for all μ. It is checked
here for every μ in the catalogue, but I have not written its proof.

## Outside type A (not tested)

Stage 2 found 116 late copies in other types:
- 64 in B5–B6;
- 32 in D5–D6;
- 16 in E6;
- 2 in F4;
- 2 in H4.

For B, D, E6 and F4 the same theory applies through Green functions (computable by the Lusztig–Shoji algorithm). That is the
natural next test. H4 is not a Weyl group and has no Springer theory, so its 2 late copies are a curiosity.

## Fact and assumption

- **Exact:** the characters, as integer class sums of floating-point traces (worst 9·10⁻¹⁶ from an integer). The Kostka–Foulkes
  polynomials, by integer combinatorics.
- **Floating point:** the layers, as in stage 1.
- **Cross-checked independently:** the charge code, against Molien's formula for every representation of S4–S9.
- **Assumed from the literature:** Garsia–Procesi's identification of the graded orbit ring with R_μ and its graded character. K2
  confirms it on our data.

## Reproduce

    OMP_NUM_THREADS=2 uv run python scripts/ladder3_data.py     # about 6 minutes on two cores
