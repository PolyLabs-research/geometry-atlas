# Type D, stage 7: a proof of the order law. Predictions

2026-12-15. Michael: "Great job, continue to push". Stage 6 (docs/symmetry/typeD-6-report.md) found the lattice law for Shoji's
modules on all of Ξ(ν), for n ≤ 11. Here half of it is proved for every n, by an explicit derivative identity. Written before any
code for this step was run. The proof itself was found while writing up stage 6.

## Notation

- y_a = x_a². For a finite set C of coordinates, Δ_D(C) = Π_{a<b in C} (y_a − y_b) and Δ_B(C) = (Π_{a∈C} x_a)·Δ_D(C).
- For ξ = (λ′; μ′) ∈ Ξ(ν), the columns of μ′ and of λ′ get disjoint sets of coordinates, and
  f_ξ = Π_{C a column of μ′} Δ_B(C) · Π_{C a column of λ′} Δ_D(C).
- H^ξ is the smallest space that contains f_ξ and is closed under W(B_n) and under derivatives.

## Claims

**T1 (covers).** If η covers ξ in Ξ(ν), then:
- η raises λ′ by one in every row of exactly one block of equal parts of ν, say rows i..j, and changes nothing else;
- in μ′ this removes the bottom j − i + 1 boxes of a column of length j;
- in λ′ it adds them to a column of length i − 1, which becomes a column of length j.

**T2 (the local identity).** Let 1 ≤ i ≤ j, with coordinates x_1, …, x_j and z_1, …, z_{i−1}. Put:
- F = Δ_B(x_1..x_j) · Δ_D(z_1..z_{i−1});
- G = Δ_B(x_1..x_{i−1}) · Δ_D(z_1..z_{i−1}, x_i..x_j).

Antisymmetrize over the j! permutations of {z_1, …, z_{i−1}, x_i, …, x_j}:

Σ_σ sgn(σ) σ(∂_{x_i} ⋯ ∂_{x_j} F) = c·G, with |c| = (i−1)! (j−i+1)! Π_{t=i−1}^{j−1} (2t+1) ≠ 0.

**T3 (the order law, one direction).** For all n and ν, ξ ≤ η in Ξ(ν) implies f_η ∈ H^ξ. Hence:
- H^η ⊆ H^ξ, so R^η is a quotient of R^ξ;
- H^{ξ∨η} ⊆ H^ξ ∩ H^η.

Proof: by T1 and T2 along a chain of covers. The other factors of f_ξ involve other coordinates, so they pass through the
derivatives and the permutations unchanged.

**T4 (chains).** Wherever Ξ(ν) is a chain, the whole lattice law holds, since K2 and K3 have no incomparable pairs to speak about.
- For ν = (n) there is more. Here f_{(a;n−a)} is a squarefree monomial of degree n − a, and H^{(a;n−a)} is the span of the
  squarefree monomials of degree at most n − a.
- So those monomials are one basis adapted to every H^ξ.

**Not claimed.** These stay open:
- the other direction of K1 (H^η ⊆ H^ξ only when ξ ≤ η);
- the inclusion H^ξ ∩ H^η ⊆ H^{ξ∨η};
- K3.

## Checks

| | Check | Prediction |
|---|---|---|
| C1 | T1 by enumeration, for every ν ⊢ n with n ≤ 16 | holds for every cover |
| C2 | T2 exactly (integer polynomial arithmetic), for all 21 pairs 1 ≤ i ≤ j ≤ 6, with the value of \|c\| | holds for all 21 |
| C3 | T3's step on the real root products: for every cover ξ ⋖ η in Ξ(ν), ν ⊢ n ≤ 6, the antisymmetrized derivative of f_ξ equals c·f_η exactly (f_η with the moved coordinates in its new column) | holds for every cover |
| C4 | the number of ν ⊢ n ≤ 11 with |Y| ≤ 840 whose Ξ(ν) is a chain, so that stage 6's law is now proved for them (read, not predicted) | (read) |

## Amendments

Allowed only before the first full run, and recorded here with their reason.
