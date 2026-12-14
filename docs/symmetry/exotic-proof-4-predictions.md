# Type B exotic Springer, part 4: what holds without Kato's theorem. Predictions

2026-12-14. Michael: "All three in the order of your choice" (a Kato-free proof, a note, type D). This is the first of the three.
Written before any code for this step was run.

## Where things stand

Part 3 proved the type-B statement for every shape and every n. The proof uses Kato's theorem (Shoji's conjecture for type B) to
know the character of Shoji's module R^ξ. Without it:
- no zero block: proved (T1, Liu–Shoji, P1);
- n ≤ 6: computed exactly for every shape (part 2's D3, part 3's M2).

**Why a full Kato-free proof is not attempted here.**
- Showing that R_X equals R^ξ (levelness) would not give its character.
- The character needs, for 0 < k < n − z, the type-A statement Frob R_{Y_[k]} = Σ g^ξ_{θ;ψ}(q) H̃_θ ⊗ H̃_ψ for the unions of orbits
  Y_[k].
- In 9 of 56 shapes with n ≤ 6 that sum has negative coefficients (part 2). So no proof by a direct sum of shifted orbit rings
  (Griffin's method) can work in general.
- Restriction to W(B_{n−1}), the route of Garsia–Procesi's proof in type A, does not determine a character on its own.

## What will be proved in the report

**K1 (one nonzero block, every n, Kato-free).** For ν = (m) and z ≥ 1,

    Frob R_X = Σ_{k=0}^{m} q^k H̃_{sort(m−k, z)}[X; q²] h_k(Y),

and this is the exotic row ξ((m), z).
- *The corners' side.* Every Y_[k] is a single S_k × S_{n−k} orbit, so T2 and Garsia–Procesi give the formula.
- *The exotic side.* By Achar–Henderson's Proposition 5.8 and Theorem 5.2 with an exact count, every x-stable W containing v
  contains the block U₀ that v generates. W/U₀ is then a segment of the other Jordan block. So g^ξ_{θ;ψ} is 1 for
  (θ; ψ) = (sort(z, m − k); (k)), k = 0..m, and 0 otherwise.

**K2 (the extreme pieces of every shape, Kato-free).** For every (ν, z):
- the characters (α; ∅) have K̃_{α, ν∪(z)}(q²);
- the characters (α; β) with |β| = n − z have q^{n−z} δ_{α,(z)} K̃_{βν}(q²);
- those with |β| > n − z vanish.

The corners' side and the exotic side agree here:
- *Corners.* Y_[0] is one orbit with blocks ν ∪ (z); Y_[n−z] is one orbit with blocks ν, times zeros.
- *Exotic side.* Achar–Henderson's Corollary 5.3(2) gives the first family. A direct count gives the rest: a W of dimension z that
  contains v is U₀, and a smaller one cannot contain v.

## Checks

| | Check | Prediction |
|---|---|---|
| CK1 | K1's formula against the exact exotic rows ξ((m), z), every m, z ≥ 1, m + z ≤ 8 (27 shapes) | equal in every character and degree |
| CK2 | K2's three families against the exact exotic rows ξ(ν, z), every ν and z ≥ 1, n ≤ 8 (111 block structures) | equal in every character and degree |

**Source.** The exact rows for n ≤ 8 are data/symmetry/exotic_springer.json. For n = 9 and 10 these families are covered at q = 1
by part 3's M3.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
