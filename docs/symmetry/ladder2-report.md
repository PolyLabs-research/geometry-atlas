# The ladder, stage 2: why ladders break. Report

2026-12-14. Michael: "continue".

- Predictions: docs/symmetry/ladder2-predictions.md, commit 998c9c7, before any stage-2 code ran.
- Scripts:
  - scripts/ladder2_data.py, 10 minutes on two cores under the heat guard, which paused it 18 times for a few seconds;
  - scripts/mckay_ladder.py, the proved part, about a minute.
- Data:
  - data/symmetry/ladder2_shapes.parquet, one row per shape (266);
  - ladder2_eigenspaces.parquet, one row per eigenspace (9,129), with its representation data;
  - ladder2_checks.json, the verdicts;
  - ladder2_run.log;
  - mckay_ladder.json.

The groups were rebuilt from their Coxeter matrices. Every group has its known order and number of conjugacy classes: A3 5, B3 10,
H3 10, A4 7, B4 20, F4 25, H4 34, A5 11, B5 36, D5 18, A6 15, B6 65, E6 25, D6 37, A7 22.

## Result: 1 of 3 held, and the two failures point to the right laws

| | Check | Result |
|---|---|---|
| N1 | rebuilt shapes reproduce stage 1; characters consistent; the coordinate representation's fake degrees are the exponents (control) | held in 266 of 266 |
| N2 | each representation's copies sit at exactly its first m fake degrees | **failed**: 240 of 2,472 representation tests, in 74 of 233 shapes |
| N3 | each irreducible vibration spreads over all of its representation's copy layers | **failed**: 89 of 4,731 vibrations, in 49 of 233 shapes |

## What the failures show

**1. Every copy sits at a fake degree, never early (2,438 of 2,438 distinct tests).**

Take a representation ρ that occurs m times on the corners, and sort its copy layers. They form a sub-multiset of ρ's fake
degrees, and the j-th copy is never before the j-th fake degree. N2 claimed they are exactly the first m. That held in 90 percent
of tests. In the rest, some copies come later.

Two typical late cases, both of type A:

| representation (dimension) | first m fake degrees | copies found |
|---|---|---|
| A6, dimension 15, m = 6 | 3, 4, 5, 5, 6, 6 | 3, 4, 5, 5, 6, **7** |
| A6, dimension 21, m = 2 | 6, 7 | 6, **8** |

This weaker law is a theorem, which the run confirms rather than tests:
- The ρ-covariants form a free module over the invariants, with generators at the fake degrees (Chevalley).
- On one orbit the invariants are constants, so the copies present at degree k are spanned by the generators of degree at most
  k, evaluated at the base corner.
- So layer k gains at most as many copies as there are fake degrees equal to k, and the counts dominate.

"Exactly the first m" needs those evaluations to be in general position, and at the uniform corner they sometimes are not.

Where the late copies happen:

| group | late (failed tests / tests) |
|---|---|
| A3, A4, B3, B4, H3 | none |
| H4 | 2 / 209 |
| F4 | 2 / 64 |
| B5, B6 | 30 / 451 and 34 / 568 |
| A5 | 6 / 62 |
| E6 | 16 / 149 |
| D5, D6 | 10 / 69 and 22 / 141 |
| A6, A7 | 50 / 217 and 68 / 339 |

They grow with rank and are commonest in type A.

The known theory that should predict them exactly is Springer theory:
- the graded multiplicities of orbit harmonics are Green-function values;
- in type A these are Kostka–Foulkes polynomials (Garsia–Procesi).

I have not checked this against our numbers yet.

**2. A vibration lives only in its representation's copy layers (0 exceptions), and usually in all of them (98 percent).**
- That a vibration stays inside its representation's copies is immediate.
- That it uses all of them failed in 89 vibrations. Every failure goes the same way: the vibration is purer than predicted.
- They come in pairs, each pure at a different layer. Examples:
  - B4 with rings 1 and 3: an 8-dimensional representation has copies at layers 3 and 5. Its two vibrations, at 6 − √2 and
    6 + √2, sit wholly in layer 3 and wholly in layer 5. A second one does the same at 8 ∓ √2 in layers 5 and 7.
  - A4 with rings 1, 2 and 3: a 5-dimensional representation at frequencies 4 and 6 sits in layers 4 and 5.
- I do not know why the Laplacian keeps these layers apart. A guess to test: the uniform corner (all ring values equal) is a
  special point, and unequal ring values would mix them.

## Representations along the ladder (read, not predicted)

- **Split eigenspaces.** 765 of the 9,129 eigenspaces contain more than one representation.
  - 644 of them are in shapes without ring symmetry, and 560 of those (87 percent) sit at whole-number frequencies. Irreducible
    eigenspaces are at whole-number frequencies only 14 percent of the time.
  - So most splits are coincidences of whole-number eigenvalues, common in Weyl-group polytopes.
  - The other 121 are in shapes with ring symmetry, where the diagram flip joins pairs of representations.
- **Stage 1's inversions, explained by representation.** All three in scope:
  - Dodecahedron: rungs 3 and 4 are its two 4-dimensional representations, starting at degrees 3 and 4. Rung 5, which comes
    last, is the 3-dimensional Galois twin, starting at degree 3. So the inversion is a degree-3 representation vibrating faster
    than a degree-4 one.
  - A4 with rings 2 and 3, and A6 with rings 3 and 4: both have ring symmetry.
    - Each representation's two copies sit at consecutive layers of opposite parity under the flip, so they never mix and give
      two pure vibrations.
    - The odd partners come later but lower. A6 with rings 3 and 4 reads layers 0, 1, 2, 3, 4, then 3, 2: the ladder goes up and
      comes back down through the partners.
    - This is L2's parity rule acting on every representation.
- **Ring-symmetric shapes against the plain rules:** 9 shapes break N2's plain version and 30 break N3's. That is expected, since
  parity changes the rule. A parity-aware law is the natural next prediction.

## The 16-cell, 24-cell and 600-cell: the whole ladder is the McKay graph (proved)

**Theorem.** Let G be one of the binary groups Q8, 2T or 2I, which are the corners of the 16-cell, the 24-cell and the 600-cell.
Then:
- each eigenspace of the edge graph is a block ρ ⊗ ρ*, of dimension (dim ρ)², with adjacency eigenvalue |S|·χ_ρ(s)/dim ρ;
- the block's polynomial degree is the McKay distance of ρ from the trivial representation;
- the frequency rises with that distance.

Proof outline:
- The graph is the Cayley graph of G on the nearest elements S to 1, and S is a union of conjugacy classes. So the adjacency matrix
  is central in the group algebra, and acts on each Peter–Weyl block by its central character.
- Under SU(2) × SU(2), the degree-k harmonics on the 3-sphere are Sym^k ⊠ Sym^k. So the block ρ ⊗ ρ* first appears at the least
  k with ρ in Sym^k restricted to G.
- Since V ⊗ Sym^k = Sym^{k+1} ⊕ Sym^{k−1}, that k is the McKay distance.
- The last claim, that frequency rises with distance, is a finite check of character values, done here.

Verification (exact class sums, Burnside's method for the character tables):

| group (polytope) | spectrum from the formula | first degree = McKay distance | frequency rises with distance | matches stage 1's measured degrees |
|---|---|---|---|---|
| Q8 (16-cell) | yes | yes | yes | yes |
| 2T (24-cell) | yes | yes | yes | yes |
| 2I (600-cell) | yes | yes | yes | yes |

The literature already has two pieces:
- the degrees (Kostant 2006, from the McKay correspondence);
- the matching of eigenspaces with representations (Ladisch 2016).

I found no statement that the frequency order follows the McKay distance.

**The 288-cell (2O), where the order can break.** Its corners are the binary octahedral group, and it has two kinds of edges:
- 6 short edges per corner, to elements of order 8;
- 8 long edges per corner, to elements of order 6.

Let r be the weight of the short edges over the long ones. Then:
- λ₂ is the coordinates exactly when r ≥ (4 − 2√2)/3 ≈ 0.391. Below that, the slowest vibration is the sign of 2O over 2T: +1
  on one inscribed 24-cell and −1 on the other.
- The whole ladder is in McKay order exactly when r ≥ (4 + 2√2)/3 ≈ 2.276.
- The two thresholds are Galois conjugates.
- At equal weights (r = 1), the degree-2 representation ties at frequency 12 with the distance-6 sign representation, and the
  distance-5 representation comes before those at distances 3 and 4.

## Fact and assumption

- **Exact:** the characters, as class sums of floating-point traces rounded to integers. Every inner product was within 10⁻⁶ of
  an integer.
- **Fake degrees:** from Molien's formula on a circle, with every coefficient within 10⁻⁴ of a non-negative integer.
- **Floating point:** layers and energies, as in stage 1, with the same 10⁻⁸ line.
- **Not done:**
  - the Springer-theory check of the late copies;
  - why some vibrations are purer than predicted;
  - a parity-aware law for ring-symmetric shapes;
  - shapes of A8, B7, B8, D7, D8, E7 and E8, whose groups are too large to enumerate here.

## Next (proposed)

- **Late copies.** Compute the Kostka–Foulkes polynomials for the type-A shapes, and test whether they give the copy layers
  exactly.
- **The purity puzzle.** Rerun the pure pairs with unequal ring values.
- **The order itself.** Rung 1 is always first, by Theorem A. Rung 2 is not always the quadrics, and inversions happen. What
  decides which representation comes next?

## Reproduce

    OMP_NUM_THREADS=2 uv run python scripts/ladder2_data.py     # about 10 minutes on two cores
    uv run python scripts/mckay_ladder.py                       # about a minute
