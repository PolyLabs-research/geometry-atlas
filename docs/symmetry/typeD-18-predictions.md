# Type D, stage 18: where the frontier's routes die. Predictions

2026-12-15. Michael: "agree, continue".

**Where things stand.** Stage 17 found that the general route count R is an upper bound for every ν with n ≤ 10, but that
"copies = min(m, R)" fails beyond two rows and (a, 1, 1). The first failures are at n = 5:
- the top orbit of (2,1,1,1);
- the orbit ((1,1,1);(1,1)) of (2,2,1).

This stage finds where the routes die.

## The general fixed-degree model (worked out on paper first)

**Stage 16's argument, for every ν.**
- **Every column, in one y-degree.** For a column of length c, the harmonics of B_c split by sign set S_C and y-degree e. At fixed e,
  all pieces have the dimension of the type-A coinvariants of degree e. Removing a sign coordinate acts as the invertible 1 + 2y∂_y.
  So the piece with sign set S_C is x^{S_C} Θ_{C∖S_C}(Ω_e^{(c)}), with Ω_e^{(c)} the all-sign piece.
- **Type D.** D_c's pieces are subspaces of these, of the same form, with their own y-parts. For c ≥ 4 these are no longer fixed by
  types alone, so they are read off the closures of ((1^c); ∅).
- **The whole module.** The piece of H^ξ with sign set S = [k] and y-degree e is x^S Θ_O(M_ξ). M_ξ is spanned by products of the
  columns' local y-polynomials over all placements of the columns, with the y-degrees adding up to e. Single boxes contribute nothing
  in y: inside S they must be μ′-singletons, outside they are free.

**Blocks.** Choose, for each column of length ≥ 2, one isotypic type (γ_O; γ_S) of its local piece. A block is the span, over all
placements, of the products of those isotypic components. M_ξ is the sum of its blocks.
- R counts each block's induced multiplicity.
- **R_real** counts the multiplicity each block actually realises.

## Checks

The closures (Kato-free) and the model are both computed here. The domain is every ν with 3 ≤ n ≤ 7 and Ξ(ν) of size at least 2.

| | Check | Prediction |
|---|---|---|
| K1 | the general model equals the closures: every ν, every orbit, k and e | holds in every case |
| K2 | [H^ξ : χ] = min(m, R_real) for every label and orbit, so blocks die one at a time and the survivors add up to m | holds in every case |

**On K2.** It is again a genuine test. If it fails, blocks interfere with each other, and the cases where they do are the next object.

**Reads (not predicted).**
- **The two smallest failures in full:** every block's induced and realised multiplicity, and the degree split (in the sign
  coordinates and in the others) of the killed blocks' local polynomials.
- **R against R_real** across the domain: how often a block dies, and whether its dying is predicted by degree alone. A Specht module
  of shape α can only live in degree ≥ n(α) in the variables it permutes.

## Amendments

Allowed only before the first full run, and recorded here with their reason.

**A1 (before any run).** The domain is restricted to ν with |Y| = n!/Π ν_i! ≤ 840, stage 6's bound. Closures of the larger n = 7
shapes are out of reach in this setting: (2,1⁵) has |Y| = 2,520 and (1⁷) has 5,040. Every ν with n ≤ 6 stays in, and so do (2,2,2,1),
(3,2,1,1), (4,1,1,1), (3,1⁴) and the other n = 7 shapes within the bound.

**A2 (before any run).** ν = (1⁶) is excluded.
- **It is trivial for both checks.** It has no free coordinates and only two orbits, so its blocks are the local pieces themselves.
  Then R_real = [H^ξ : χ], and K1 and K2 hold by construction.
- **It is slow.** Splitting its length-6 column into isotypic parts runs over a 720-element group in pure Python.
