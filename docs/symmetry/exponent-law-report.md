# Proving the exponent law: report

2026-12-14. Michael: "agree, 1".

- Predictions: docs/symmetry/exponent-law-predictions.md, commit afd76b0.
- The theorem and its proof: docs/symmetry/exponent-law.md.
- Exact checks:
  - scripts/exponent_law_certify.py, 2 minutes 45 seconds, single core;
  - data/symmetry/exponent_law_certificates.json and exponent_law_run.log.
- Lean:
  - lean/AtlasProofs/ExponentLaw.lean, with statements registered in 09d2a00 before any proof and proved in c93adae;
  - the full check log is data/symmetry/lean_check.log.

## Result: 4 of 4 held

| | Check | Result |
|---|---|---|
| X1 | general position (GP), exactly, in all 373 catalogue shapes | **held**: the gradients of orbit power sums reach the largest dimension the exponents allow at every degree, in every shape |
| X2 | at unit weights, the slowest vibration has energy in every predicted layer, exactly | **held** in all 373 shapes. The eigenvalue was isolated exactly by Sturm counts in all of them. In 7 layer tests the gcd was nontrivial, and a Sturm count showed the eigenvalue is not a root |
| X3 | the F4 diagram flip reverses the degree-6 invariant and fixes the degree-8 one | **held** (exact over Q(√2)) |
| X4 | Lean: Vandermonde lemmas for types A, B, D and the parity lemma, no sorry | **held**: built with no sorry, only the three standard axioms, statements unchanged since registration, nanoda 33,043 declarations with no errors, kernel replay of the export, tamper controls as predicted |

Two details of the exact checks:
- **Ring symmetry.** For shapes with ring symmetry, the eigenvector is computed on the subspace fixed by the symmetry. That is
  where p* lies, and it removes a common factor that the symmetry otherwise forces into every gcd. A first trial without this
  step needed a numerical fallback, which the final version does not.
- **Fields.** The arithmetic is in Q (types A, D, E), Q(√2) (B, F4) and Q(√5) (H3, H4). Points are written by their inner
  products with the unit normals, so reflections are exact matrices.

## What is now proved

- **Stage 1's prediction L2 is a theorem for every catalogue shape.** The slowest vibration, written as polynomials in the corner
  coordinates, has degree exactly the r′-th even exponent of the group, with energy in exactly those layers. This now includes the
  omnitruncated 24-cell (degree 7), which stage 1 only read.
- **Beyond the catalogue:**
  - in types A, B and D, the law (degree at most e_{r′}, the right layers) holds for every corner position, and with exactly
    those layers for all but a nowhere-dense set of weightings;
  - in the exceptional types it holds for all ring values outside a proper algebraic set, when the ring set has no symmetry.
- **What rests on what:**
  - on paper: Theorem A, Solomon's theorem (1963), averaging and Schur orthogonality;
  - in Lean: the Vandermonde facts and the parity lemma;
  - by exact computation: the rest.
