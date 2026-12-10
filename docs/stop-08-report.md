# Stop 8 report: linear algebra

2026-12-10. Predictions: docs/stop-08-predictions.md (commit aaa55dd, before any code).
Verdicts: data/linear/judge.json. Sources: docs/sources.md rows 127 to 138.

Kept small on purpose. Nothing new is built from scratch: every matrix comes from an earlier stop.

## Result

9 of 9 predictions held.

| | Prediction | Result |
|---|---|---|
| M1 | Smith normal form of each Cartan matrix spells stop 2's centre | held (31) |
| M2 | Smith normal form of each root lattice's Gram matrix | held (31) |
| M3 | Planes: full rank; det(N N^T) = (q+1)^2 q^(v-1); rank mod p = 4, 7, 10, 16, 29, 28, 37 | held (7 planes) |
| M4 | det(character table)^2 = product of centraliser orders | held (20 tables) |
| S1 | Cartan eigenvalues from stop 1's exponents and Coxeter number | held (31; largest difference 6e-15) |
| S2 | Signature of each of stop 1's 125 Gram matrices matches its kind | held |
| K1 | Smallest real Clifford modules, n = 0..10, both signs; period 8 | held |
| K2 | Complex spinor dimension = stop 2's spin representations, so(5) to so(17) | held |
| K3 | Vector fields on spheres = Radon-Hurwitz, N = 1..32 | held |

## What was built (data/linear/)

smith_normal_forms (62), plane_matrices (7), character_determinants (20), cartan_spectra (31),
signatures (125), clifford (22), vector_fields_on_spheres (32), spin_join (13).

## How the Clifford part works

The products of the n generators form 2^n monomials. A family of monomials that square to +1 and
commute splits the algebra into equal pieces, and a largest such family gives the smallest module.
Finding it is a question about a quadratic form over the field with 2 elements. The search found the
same size from every one of 61 random orders, and an exhaustive search agrees for n up to 6.

The geometric consequence: a sphere in N-dimensional space carries at least k independent vector
fields whenever the smallest module of k negative squares divides N. That gives 0 on every
even-dimensional sphere, 3 on the 3-sphere, 7 on the 7-sphere, 8 on the 15-sphere.

## Joins to earlier stops

- Stop 1: exponents and Coxeter numbers (eigenvalues); all 125 Gram matrices (signatures).
- Stop 2: Cartan matrices and centres; spin representation dimensions.
- Stop 3: character tables. Stop 5: incidence matrices. Stop 7: root-lattice Gram matrices.

## Limits

1. A thin slice of the field: no canonical forms beyond Smith's, no matrix groups, no numerical linear algebra.
2. The Smith normal form of the planes' incidence matrices themselves was not computed (only rank, a
   determinant, and the rank modulo p).
3. The Clifford module sizes rest on the family-size argument, which is from memory; that all maximal
   families have one size has no source here (row 138), only the computation.
4. That the spheres carry no more vector fields than this (Adams) is a label, not tested.

## Reproduce

    uv run python -m atlas.stop08.build   # a few seconds; needs earlier stops' data
    uv run python -m atlas.stop08.judge
