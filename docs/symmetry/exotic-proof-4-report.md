# Type B exotic Springer, part 4: what holds without Kato's theorem. Report

2026-12-14. Michael: "All three in the order of your choice". Predictions: docs/symmetry/exotic-proof-4-predictions.md (commit 93a66ca).

**Records**
- **Script:** scripts/exotic_modules.py ck.
- **Data:** data/symmetry/exotic_modules.json, section CK, and exotic_modules_ck_run.log.

## Result

| | Check | Result |
|---|---|---|
| CK1 | one nonzero block: Σ_k q^k H̃_{sort(m−k,z)}[X; q²] h_k(Y) against the exotic rows ξ((m), z), m + z ≤ 8 | **held**: 27 of 27, every character and degree |
| CK2 | the extreme pieces of every shape against the exotic rows, n ≤ 8 | **held**: 111 of 111 |

## What is proved without Kato's theorem

**One nonzero block (K1).** For every n, every shape with one nonzero block and a zero block satisfies the type-B statement.

    Frob R_X = Σ_{k=0}^{m} q^k H̃_{sort(m−k, z)}[X; q²] h_k(Y)    (ν = (m), z ≥ 1).

- *Corners.* Each Y_[k] is one orbit: the first k coordinates are all the nonzero value, and the rest have blocks m − k and z. So T2
  and Garsia–Procesi give the formula.
- *Exotic side.*
  - Take x with Jordan blocks m and z, and v generating the z-block U₀ (part 3's identity (I)).
  - An x-stable W containing v contains U₀, and W/U₀ is the unique x-stable subspace of its dimension in the m-block.
  - So Achar–Henderson's generalised Hall polynomial is 1 for (sort(z, m − k); (k)) and 0 otherwise.
  - Their Proposition 5.8 and Theorem 5.2 then give the same formula.

**The extreme pieces of every shape (K2).** For any ν and z, the characters (α; β) with |β| = 0 or |β| ≥ n − z agree with the exotic
row.
- *Corners.* Y_[0] is the orbit with blocks ν ∪ (z), and Y_[n−z] is the orbit with blocks ν times zeros.
- *Exotic side.* Achar–Henderson's Corollary 5.3(2) gives |β| = 0. For |β| = n − z, the only W of dimension z containing v is U₀.

**Together with earlier parts.** Without Kato, the type-B statement is now proved:
- with no zero block;
- with one nonzero block;
- for these two families of characters in every shape;

and computed for every shape with n ≤ 6.

## What is not proved, and why

**What remains.** The middle pieces 0 < |β| < n − z of shapes with two or more nonzero blocks. They need, for the union of orbits
Y_[k], the type-A identity

    Frob R_{Y_[k]} = Σ_{θ,ψ} g^ξ_{θ;ψ}(q) H̃_θ ⊗ H̃_ψ.

**Ruled out:**
- *A direct sum of shifted orbit rings.* In 9 of 56 shapes with n ≤ 6 the coefficients include q − 1 for a type with no orbit
  (part 2).
- *Restriction to W(B_{n−1})* (Garsia–Procesi's route in type A) does not determine a character by itself.
- *Levelness* (R_X = R^ξ without Kato) would not give the character either.

So a Kato-free proof of these middle pieces would amount to reproving Achar–Henderson-type geometry on the orbit-harmonics side. It
is left open. With Kato's theorem the statement holds for every shape (part 3).

## Update after the note's independent review

**The open middle pieces, restated.** By the Hall reduction (part 3's update), the character part of the zero-block case is a type-A
statement. Inserting z zero coordinates into the S_k × S_{n−z−k}-set Y′ (points with multiplicities ν) should act on its orbit
harmonics by H̃_κ ↦ H̃_{κ∪(z)} in the alphabet X. For a single orbit this is Garsia–Procesi.

**The obstruction is classical.** The negative coefficients that rule out a direct-sum proof are classical Hall polynomials, and they
occur already for z = 0.

