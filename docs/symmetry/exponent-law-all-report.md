# The exponent law for every Wythoffian polytope: report

2026-12-14. Michael chose four directions in order; this is the second, "exponent law for every shape".

**Records**
- Predictions: docs/symmetry/exponent-law-all-predictions.md, commit 39ad9cb, before any code for this step ran.
- A trial on H3, F4 and A3 ran after registration, without writing anything. The predictions were not changed.
- Script: scripts/exponent_law_all.py, 206 seconds on two cores. The heat guard paused it once, for five seconds.
- Data:
  - data/symmetry/exponent_law_all.json: one record per ring set, 3,502 in all;
  - exponent_law_all_run.log.
- The diagnostics below were run after the verdicts, as reads (see the last section).

## Result: 2 of 5 held

| | Check | Result |
|---|---|---|
| Z1 | (GP) at equal ring values for all 482 exceptional ring sets | **failed in 2**: E7:1110100 (structural) and E7:0001011 (an accident of equal ring values) |
| Z2 | no accidental zeros at unit weights, exceptional | **failed in 3**: the two above and E8:10000100 (exact eigen-coordinates) |
| Z3 | control: agreement with the 373 catalogue certificates | held: 373 of 373 agree |
| Z4 | no accidental zeros at unit weights, classical, rank ≤ 9 | **failed in 17 of 3,020**: 13 exact eigen-coordinate shapes and 4 single empty layers |
| Z5 | type A: p\* from S·D equals the weighted path's eigenvector | held: 1,009 of 1,009, worst 1.4·10⁻¹⁵ |

All 482 exceptional and 3,020 classical ring sets were decided exactly: 290 layer tests needed the Sturm fallback, and nothing was
left undecided.

## What holds

The exponent law, with degree exactly e_{r′} and energy in exactly the layers e₁ to e_{r′}, holds at equal ring values and unit
weights in:
- every Wythoffian polytope of E6 (63), F4 (15), H3 (7) and H4 (15), with no corner limit;
- E7 in 125 of 127 ring sets, and E8 in 254 of 255;
- 3,003 of the 3,020 classical ring sets up to rank 9.

Before this step, only the catalogue's 2 E8 shapes and 11 E7 shapes were covered.

## What failed, and what it teaches

**1. E7 ringed at 1, 2, 3, 5 (table order): the law needs the right exponents, not W's.**
- J = {4, 6, 7} is three mutually orthogonal A1's (3A1).
- The H-even invariant gradients at x₀ gain rank at degrees 2, 6, 8 and 12. That holds at equal ring values and at two random
  points of the face: [1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 4] for t = 1 to 11.
- The degree-10 invariant of E7 never adds a direction. So (GP) fails on the whole face, and the slowest vibration has degree 11
  there, not E7's fourth exponent 9.
- 2, 6, 8, 12 are the degrees of F4. Howlett's theory of normalizers of parabolic subgroups (from memory, not checked here) gives
  W(F4) as N(W_J)/W_J for the 3A1 parabolic of E7 that acts on a 4-dimensional fixed space. That would explain it: the restriction
  of the invariants to the face is governed by the group acting on the face.
- **The correct general statement.** The proof in exponent-law.md already gives it, with e_k read as the degrees − 1 at which the
  H-even gradients at x₀ gain rank, the jump points of G_t. (GP) is exactly the claim that these jump points are W's H-even
  exponents. That is true in the whole catalogue and in 3,500 of the 3,502 ring sets here, but not always.

**2. E7 ringed at 4, 6, 7: an accident of equal ring values.**
- J = A3 + A1.
- At two random points of the face the gradients gain rank at 2, 6 and 8, as the law says.
- At equal ring values one direction comes late: the rank is 2 at t = 7 and 3 only at t = 9. So the uniform polytope's slowest
  vibration has degree 9, not 7.

**3. Fourteen multi-orbit shapes whose coordinates are the slowest vibration.**
- In these, every layer above the first is empty because p\* is parallel to x₀.
- The exact criterion is S·(2m) ∝ 1 (Proposition 4.1 of the note: then the shape is θ₂-spectral itself), and it holds exactly in
  each:

| ring set | m (edges of each kind at a corner) | S·(2m) |
|---|---|---|
| E8:10000100 (Bourbaki 1 and 7; 181,440 corners) | 16, 20 | 2, 2 |
| A7:1010101 | 2, 4, 4, 2 | 1, 1, 1, 1 |
| A9:010010010 | 6, 9, 6 | 2, 2, 2 |
| B4:0101 | 4, 2 | 1, 1 |
| B7:0010100 | 8, 6 | 1, 1 |
| B8:00100010 | 16, 8 | 2, 2 |
| B9:001000001 | 24, 6 | 3, 3 |
| B9:001001001 | 12, 9, 3 | 1, 1, 1 |
| D7:0010100 | 6, 8 | 1, 1 |
| D8:01000100 | 8, 16 | 2, 2 |
| D9:100000100 | 6, 24 | 3, 3 |
| D9:100100100 | 3, 9, 12 | 1, 1, 1 |
| D9:001000010 | 18, 15 | 4, 4 |
| D9:001000001 | 18, 15 | 4, 4 |

- **B4:0101 is not an accident.** It is the rectified 24-cell, one-orbit under F4, which the catalogue builds from F4.
- **The other 13 are accidents of the edge counts, and each is a multi-orbit uniform polytope that is itself θ₂-spectral.** So the
  one-orbit rule (coordinates are eigenvectors exactly when the rings form one orbit) holds in all 373 catalogue shapes but fails
  beyond them, from rank 7 up.
- **In type A the accident has a closed form.**
  - By the path reduction (Z5), the coordinates are eigenvectors exactly when φ is linear in the block index.
  - The path equation shows that φ_b = b solves it exactly when μ_{b−1} − μ_{b+1} (with μ₀ = μ_{ℓ+1} = 0) is linear in b.
  - For five blocks this means μ = (a, 2c, a + c, 2c, a), giving (1, 2, 2, 2, 1) (A7:1010101).
  - For four blocks it means (c, 3c/2, 3c/2, c), giving (2, 3, 3, 2) (A9:010010010).
  - Both families go on in higher rank.

**4. Four shapes with one empty middle layer.**
- These are A7:1110111, B4:0111, B8:00101010 and D8:01010100. Layer 3 carries no energy at unit weights, but layer 5 does.
- In each, S·(2m) is proportional to (1, −1, 1) on the three ring orbits.
- B4:0111 is the truncated 24-cell, built in the catalogue from F4, where 3 is not an exponent, so its layer 3 must be empty.
- The other three are not explained here.

## Read, not predicted

- **Type A sign patterns.** The signs of φ's coefficients on the discrete orthogonal polynomials take 90 different patterns. There is
  no single pattern, so no proof in every rank of the simple kind hoped for; zeros do occur (above).
- **Margins.** The smallest relative |q(μ\*)| among layers that passed is 3.6·10⁻⁷, in the top layer of the omnitruncated 9-simplex
  (A9, all rings). Thirty passing layers are below 10⁻³, mostly top layers of all-ring or nearly all-ring shapes, where the energy
  is small (as in the omnitruncated 24-cell's 0.3%). Each was decided exactly, by gcd 1. The failures above sit at exactly 0.
- **Run time.** E8 took 60 seconds and D9 39 seconds; everything else took less.

## What it means

**For the note.** Without a corner limit, the exponent law holds for every uniform Wythoffian polytope of E6, F4, H3 and H4, and of
E7 and E8 but for three ring sets. The theorem needs one change to be true in general: e_k must be read as the jump points of G_t,
which can differ from W's H-even exponents, as in E7's 3A1 face. That face behaves like F4.

**Unit weights are special.**
- Theorem part (3), all layers for weights outside a thin set, stands.
- At unit weights some layers can be empty, and in 13 shapes all of them above the first are. These shapes are θ₂-spectral
  polytopes outside the one-orbit family.

**Classical types in every rank.**
- General position (GP) is proved.
- The unit-weight statement is not true in every rank: it fails at ranks 7 to 9. It could at most hold away from explicit families
  such as type A's linear-φ compositions.

Possible next steps:
- the relative-group statement as a theorem, with N(W_J)/W_J computed for every parabolic;
- the full list of eigen-coordinate compositions in types A, B and D.

## Diagnostics (reads, after the verdicts)

scripts/exponent_law_all_diag.py, output data/symmetry/exponent_law_all_diag.log:
- the E7 gradient ranks up to t = 17, at equal and at two random ring values;
- the types of J;
- the exact S·(2m) for E8:10000100 and every failing classical ring set.

They are the source of the numbers quoted above.

## Reproduce

    uv run python scripts/exponent_law_all.py        # about 3.5 minutes on two cores
