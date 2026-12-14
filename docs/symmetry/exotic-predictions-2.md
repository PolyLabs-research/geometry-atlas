# Type B and Kato's exotic Springer theory: second registration (X4′, X5)

2026-12-14, after the first run of docs/symmetry/exotic-predictions.md. Written before any code for these checks was run.

## Why a second registration

X4 failed as registered, but the test itself was faulty. It took each representation's graded multiplicities from stage 2,
where representations are named only by their fake degrees. In W(B_n) different characters can share fake degrees: 67 of the 87
shapes had such a collision, and stage 2's records kept one of each colliding pair. So X4 stays failed in the record. The
replacement below computes the characters directly.

## What will be computed

For each of the 87 type-B shapes with n ≤ 6, in stage 2's scope:
- **The corners.** All signed permutations of the base corner x₀ = Σ_{i∈R} ω_i, with ω_i dual to the unit simple normals, in
  standard coordinates.
- **The layers.** Built up to stage 1's highest layer for the dimension (scripts/ladder_data.py).
- **The character of each layer.** Taken at one signed permutation of each signed cycle type, matched to Chevie's classes of
  W(B_n). The convention is fixed by the class sizes, which must all agree.
- **The decomposition** into Chevie's irreducible characters. The multiplicities must round to integers within 10⁻⁶.

## Predictions

**X4′.** For every one of the 87 shapes whose layers reach the top (stage 1's "saturated"):
- the top layer carries a single irreducible character ξ, once;
- the whole graded character of the corners equals the exotic fibre's over ξ, for every character in every layer.

For the shapes whose top layer lies beyond the computed ones, the computed layers are compared with the exotic fibre that matched
the Hilbert series, and they must agree.

**X5 (the rule from block structure to orbit).** For the shapes with no zero block (the short node ringed), ξ = (∅, ν), where ν is
the multiset of block sizes. This is read off the Hilbert-series matches of the first run: 16 shapes with n ≤ 5, including all
n-cubes. So it is tested here on characters, not on new shapes.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
