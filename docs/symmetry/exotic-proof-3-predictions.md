# Type B exotic Springer, part 3: are the corners' rings Shoji's modules? Predictions

2026-12-14. Michael: "Again, great work Claude, yes continue", to my recommendation at the end of part 2. Written before any code
for this step was run.

## The question

**The corners' ring.** For a type-B shape, X = W·x₀ (W = W(B_n)), R_X = ℂ[x]/gr I(X), and H_X = (gr I(X))^⊥ is its space of
harmonics. Under the apolar pairing H_X is closed under derivatives, and R_X ≅ H_X as graded W-modules.

**Shoji's module.** For a bipartition ξ, Shoji's module (Achar–Henderson, Conjecture 6.5; Shoji 2004, §3.13) is

    R^ξ = ℂ[x]/Ann(V^ξ),

where:
- V^ξ is the irreducible χ^ξ realised in the polynomials of degree b(ξ);
- Ann(V^ξ) is the set of p with p(∂) killing V^ξ.

Kato's 2024 abstract says its graded character is the Kostka function, Σ_χ K̃_{χ,ξ}(q) χ, for every ξ (the type-B case proved
earlier).

**The polynomial.** For ξ = (λ; μ), split the coordinates into one group per column of λ and one per column of μ, and set

    f_ξ = Π_{columns c of λ} Π_{i<j in c} (x_i² − x_j²) · Π_{columns c of μ} ( Π_{i in c} x_i · Π_{i<j in c} (x_i² − x_j²) ).

- f_ξ is the product of the positive roots of the reflection subgroup W′_ξ = Π_c W(D_{|c|}) × Π_c W(B_{|c|}).
- Its degree is b(ξ) = 2n(λ) + 2n(μ) + |μ|.
- Its W-span is χ^ξ: it is a nonzero quotient of Ind(χ^{(λ;∅)} ⊠ χ^{(∅;μ)}), which is irreducible.

**The question:** is R_X = R^ξ as quotients of ℂ[x], for ξ the block rule's orbit ξ(ν, z)?

## What will be proved in the report

**Lemma L (every shape, every n).**
- *Statement.* Let X be finite and W-stable, and W′ ⊆ W a reflection subgroup with root product π. If π(a) ≠ 0 for some a ∈ X,
  then π ∈ H_X.
- *Sketch.* The measure Σ_{w∈W′} sgn(w) δ_{w·a} lives on X. It kills every polynomial of degree below deg π, and it pairs the
  polynomials of degree deg π with π (Steinberg: anti-invariants are multiples of π).
- *Application.* Place the corner's coordinates in the columns:
  - column j of λ: the zero block once, and one coordinate of each block with ν_i ≥ j;
  - column j of μ: one coordinate of each block with ν_i ≥ z + j.

  Each column then holds distinct absolute values, and the μ-columns hold no zero, so f_ξ ≠ 0 at that corner.
- *Consequence.* V^ξ ⊆ H_X, hence R_X ↠ R^ξ, for every type-B shape and every n. The block rule, read off the data in X6, is the
  placement that makes this possible.

**P1 (no zero block, every n).** R_X = R^{(∅;ν)}.
- The socle of R_X = R_Y ⊗_{ℂ[y]} ℂ[x] is x₁⋯x_n times the socle of type A's Garsia–Procesi ring R_Y.
- That ring's socle is its top degree (Garsia–Procesi, as cited by Achar–Henderson (6.10), with Lemma L in type A).
- So R_X's socle is its top degree, which is V^{(∅;ν)}. Together with T1 and Liu–Shoji, this proves Shoji's conjecture for
  (∅; ν) independently of Kato.

**P2 (every shape, conditional).** R_X = R^ξ exactly when dim R^ξ = |X|. Given Kato's theorem, this is the identity

    (I)   Σ_χ K̃_{χ, ξ(ν,z)}(1) χ = Ind_{S_ν × W(B_z)}^{W(B_n)} 1,

in Frobenius terms h_z(X) h_ν[X + Y]. Given (I), the type-B statement holds for every shape and every n.

## Checks

| | Check | Prediction |
|---|---|---|
| M0 | control for P1: for every ν ⊢ n ≤ 6, the derivative closure of the S_n-span of the Specht polynomial Δ_ν has, degree by degree, the dimensions Σ_λ f^λ K̃_{λν}(q) | holds for all |
| M1 | for n = 3 to 10, every irreducible character of W(B_n) occurs once in its lowest fake degree b (so V^ξ is the only copy of χ^ξ in degree b(ξ)) | holds for all |
| M2 | for all 116 type-B ring sets with n ≤ 6 (60 with no zero block, 56 with one), the derivative closure of V^ξ has the dimension of R_X in every degree | holds for all 116, so R_X = R^ξ for each |
| M3 | identity (I) for n = 3 to 10 and every block structure (ν nonempty, z ≥ 0): the exotic row ξ(ν, z) at q = 1 equals the coefficients of h_z(X) h_ν[X + Y], every character | holds for all 408 |

**How M2 is computed.**
- In the reduced form ⊕_S x^S D_S, mod two primes.
- It is compared piece by piece with T2's pieces: dim D_{S,e} against dim (R_{Y_S})_e.
- A dimension above R_X's anywhere would contradict Lemma L. That is also checked.

**What M3 adds.** Its n ≤ 6 part follows from D3. For n = 7 and 8 only Hilbert series were tested before (X6); n = 9 and 10 are new.

## Read, not predicted

- The literature status of (I): D. Kim's theorem on exotic total Springer representations, and Kato's reference for type B.
- Whether (I) follows from Achar–Henderson's Proposition 5.8 at t = 1. Part 2's reading saw generalised Hall polynomials at 1
  counting orbits, for n ≤ 6.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
