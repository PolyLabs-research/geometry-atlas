# The exponent law

2026-12-14. Found in stage 1 of the ladder (docs/symmetry/ladder-report.md, L2: 372 of 372 shapes) and proved here. The
predictions for this step are in docs/symmetry/exponent-law-predictions.md (commit afd76b0) and the results in
exponent-law-report.md.

## Setting

- W is a finite irreducible reflection group on V = ℝ^d, with unit simple normals n_i, fundamental weights ω_i
  (⟨ω_i, n_j⟩ = δ_ij) and Gram matrix C = (⟨n_i, n_j⟩).
- The ringed set R ≠ ∅, J = [d] ∖ R, the base corner x₀ = Σ_{i∈R} a_i ω_i with every a_i > 0, and X = W x₀.
- L_c is the Laplacian of the edge graph with positive weights c on the |R| edge orbits.
- Basic invariants f_1, …, f_d have degrees d_i and exponents m_i = d_i − 1, with f_1 = |x|².
- **H** is the group of isometries h that normalize W and fix x₀ and c. For the catalogue (uniform, unit weights) it is the group of
  diagram automorphisms preserving R. H is finite and acts on the invariant ring S^W.
  - An invariant is **H-even** if H fixes it.
  - The **H-even exponents** e₁ ≤ e₂ ≤ … are the degrees minus one of the H-fixed elements of a homogeneous basis of the
    indecomposables of S^W chosen H-isotypically.
- **r′** is the number of H-orbits on R. It equals dim Fix(W_J)^H, since Fix(W_J) = span{ω_i : i ∈ R} and H permutes these.
- **G_k** = span{∇f(x₀) : f ∈ S^W H-even, deg f ≤ k + 1}. These subspaces of Fix(W_J)^H are increasing in k.
- **P_k** is the space of functions on X that are restrictions of polynomials of degree ≤ k. Layer k is P_k ⊖ P_{k−1}.
- **(GP)** means dim G_{e_k} ≥ k for every k ≤ r′.

## Theorem

By Theorem A of the note, the λ₂ eigenspace of L_c is E₁ = {x = w x₀ ↦ ⟨y, w p*⟩ : y ∈ V}, for a point p* of the open face
{x ∈ C : J(x) = J}. Assume (GP). Then:

1. Every function in E₁ is the restriction of a polynomial of degree at most e_{r′}. The energy of E₁ lies only in the layers
   e₁, …, e_{r′}.
2. The energy of E₁ in layer 1 = e₁ is positive.
3. For all H-invariant positive weightings c outside a closed nowhere-dense subset, the energy of E₁ is positive in each of the
   layers e₁, …, e_{r′}. In particular its polynomial degree is exactly e_{r′}.

## Proof

**Step 1 (equivariant maps of bounded degree).** For a ∈ Fix(W_J) let f_{y,a}(w x₀) = ⟨y, w a⟩. This is well defined because W_J
fixes a. Then:
- (a) the V-isotypic part of P_k is {f_{y,a} : y ∈ V, a ∈ G̃_k}, where G̃_k = {F(x₀) : F : V → V a W-equivariant polynomial map
  of degree ≤ k};
- (b) G̃_k = span{∇f_i(x₀) : m_i ≤ k}.

Proof of (a):
- If F is equivariant of degree ≤ k with F(x₀) = a, then f_{y,a} is the restriction of the degree-≤k polynomial ⟨y, F(x)⟩,
  because F(w x₀) = w a.
- Conversely, the V-isotypic part of P_k is a W-subrepresentation of L²(X), so it is {f_{y,a} : a ∈ U} for a subspace U of
  Fix(W_J). This uses Frobenius reciprocity: V-isotypic functions on W/W_J are exactly the f_{y,a}.
- For a ∈ U the map x ↦ (f_{e_1,a}(x), …, f_{e_d,a}(x)) is the restriction of a polynomial map F₀ of degree ≤ k.
- Averaging, F = |W|⁻¹ Σ_w w⁻¹ F₀(w ·) is equivariant of degree ≤ k. On X it agrees with x ↦ w a, so F(x₀) = a.

Proof of (b): by Solomon's theorem (Nagoya Math. J. 22, 1963), the W-equivariant polynomial maps V → V form a free S^W-module
with basis ∇f_1, …, ∇f_d. An equivariant map of degree ≤ k is Σ_i g_i ∇f_i with invariants g_i of degree ≤ k − m_i. At x₀ the
g_i are numbers, and they vanish unless m_i ≤ k.

**Step 2 (Schur orthogonality).** V is absolutely irreducible, so |W|⁻¹ Σ_w (w a)(w b)ᵀ = (⟨a, b⟩/d)·I. Hence
⟨f_{y,a}, f_{y′,b}⟩_{L²(X)} = (|X|/d)⟨y, y′⟩⟨a, b⟩. The map a ↦ {f_{y,a}} is therefore an isometry up to a constant, and it takes:
- orthogonal subspaces of Fix(W_J) to orthogonal subspaces of L²(X);
- G̃_k ⊖ G̃_{k−1} onto the V-isotypic part of layer k.

So the energy of E₁ = {f_{y,p*}} in layer k is |π_{G̃_k ⊖ G̃_{k−1}} p*|²/|p*|², whatever y is.

**Step 3 (parity).**
- H commutes with L_c, so it maps E₁ to itself.
- The Perron ray of Lemma 3.2 is unique, so h p* = p* for h ∈ H.
- Choose the basic invariants H-isotypically. If f lies in a nontrivial isotypic component, then so does ∇f(x₀), as an element of
  Fix(W_J) under H, because h fixes x₀. So ∇f(x₀) is orthogonal to the H-fixed vector p*. For H of order 2, which is every case
  in the catalogue, this is the Lean lemma parity_orthogonal.
- Hence π_{G̃_k ⊖ G̃_{k−1}} p* = π_{G_k ⊖ G_{k−1}} p*.

**Step 4 (conclusion).**
- (1) By (GP), dim G_{e_{r′}} ≥ r′ = dim Fix(W_J)^H, so p* ∈ G_{e_{r′}}. By Step 1 the functions of E₁ have degree ≤ e_{r′}. By
  Steps 2 and 3, energy appears only in layers k with G_k ≠ G_{k−1}, and these are H-even exponents ≤ e_{r′}.
- (2) G_1 = ℝ x₀, since ∇|x|² = 2x. Write p* = Σ_{i∈R} b_i ω_i (all b_i > 0) and x₀ = Σ a_j ω_j. Then ⟨p*, x₀⟩ =
  Σ b_i a_j (C⁻¹)_{ij} > 0, because C⁻¹ is entrywise positive for irreducible W. So the projection onto layer 1 is nonzero.
- (3) By the note's Proposition 4.1(ii), c ↦ ℝ_{>0} p*(c) is a bijection from positive weightings up to scale onto the rays of
  the open face, with a rational inverse. Since it is equivariant, H-invariant weightings correspond to H-fixed rays.
  - For each layer k ≤ e_{r′} with G_k ≠ G_{k−1}, pick h ≠ 0 in G_k ⊖ G_{k−1}.
  - The function c ↦ ⟨p*(c), h⟩ is real-analytic, since p*(c) is the eigenvector of a simple eigenvalue of S D_c. It is not
    identically zero, since its image is an open set of rays.
  - So its zero set is closed and nowhere dense, and outside the finite union of these sets every such layer carries energy.

∎

## When (GP) holds

**Proposition A (types A, B, D: every x₀ in the open face).** (GP) holds. In each type, the gradients at x₀ of the relevant basic
invariants, read on the blocks of equal coordinates, form a Vandermonde matrix after a diagonal scaling. The three
matrix facts are proved in Lean (lean/AtlasProofs/ExponentLaw.lean).

- **A_{n−1}** (S_n on the hyperplane Σx = 0).
  - x₀ has ℓ = |R| + 1 distinct coordinate values v_1, …, v_ℓ in blocks. Fix(W_J) is the block-constant vectors of sum zero.
  - The power sums p_k have ∇p_k(x) = k·(x_j^{k−1}), projected to the hyperplane, with exponents 1, …, n−1.
  - The vectors (v_b^t)_b for t = 0, …, ℓ−1 are independent (Vandermonde, `powers_nonsingular`). So t = 1, …, ℓ−1 are independent
    modulo the constants: dim G_k = min(k, |R|).
  - With the flip −w₀ preserving R, x₀ is antisymmetric and Fix(W_J)^H is the antisymmetric block vectors. Only even-degree power
    sums are H-even (−w₀ acts on degree k by (−1)^k), giving odd powers t = 1, 3, …. On the r′ = ⌊ℓ/2⌋ positive values these form
    a nonsingular matrix (`odd_powers_nonsingular`).
- **B_n** (signed permutations).
  - x₀ has |R| distinct nonzero absolute values v_b, and possibly a zero block. Fix(W_J) is the block vectors vanishing on the zero
    block.
  - The basic invariants p_{2k} = Σ x_j^{2k} have gradients 2k·(x_j^{2k−1}) and exponents 1, 3, ….
  - The odd powers are nonsingular (`odd_powers_nonsingular`).
- **D_n** (even signed permutations).
  - The basic invariants are p_2, …, p_{2n−2} and the Pfaffian e_n = x_1⋯x_n, of exponent n−1, with ∇e_n(x) = e_n(x)·(1/x_j)_j.
  - If at most one of the nodes n−1, n is ringed, x₀ has all coordinates nonzero. Its |R| distinct absolute values carry signs that
    every relevant gradient shares, since they are all odd functions.
  - Then {1/x, x, x³, …} times x is {1, x², x⁴, …}: a Vandermonde in v_b² (`pfaffian_powers_nonsingular`), or without the Pfaffian
    the odd powers again.
  - If both or neither of n−1, n are ringed with equal ring values, the swap σ of the two legs fixes x₀ and reverses e_n. Only the
    p_{2k} are H-even, and the odd powers apply.
  - If both are ringed with unequal values, σ does not fix x₀, all coordinates are nonzero, and the first case applies.

**Proposition B (types E6, E7, E8, F4, H3, H4).** (GP) holds at the uniform point of every catalogue shape. This is an exact
computation over Q, Q(√2) or Q(√5): gradients of orbit power sums reach the largest possible dimension at every degree
(exponent-law-report.md, X1). Each condition dim G_{e_k} ≥ k is the non-vanishing of a minor, a polynomial in the ring values. So
for ring sets without diagram symmetry, (GP) then holds for all ring values outside a proper algebraic subset of the face.
- With symmetric ring values the even invariants are fewer, so the condition is a different one, checked here only at the uniform
  point.

**The F4 flip (exact, X3).** The diagram flip τ of F4, an isometry exchanging long and short root directions, has these parities:
- it reverses the degree-6 basic invariant, since long minus short root power sums of degree 6 is nonzero;
- it fixes the degree-8 one, since long plus short of degree 8 is not a multiple of |x|⁸.

So a τ-symmetric ring set has even exponents beginning 1, 7.

## For the catalogue

**Proposition C (exact, X2).** In each of the 373 catalogue shapes, with unit weights, every layer e₁, …, e_{r′} carries energy
(exponent-law-report.md).
- The eigenvector of the smallest eigenvalue of S·D (D = diag 2m_i) is written as a column of the adjugate in K[t], restricted to
  the H-fixed subspace.
- Each layer's direction gives a polynomial q.
- Either gcd(q, charpoly) = 1, or (in 7 cases) a Sturm count shows the eigenvalue is not a root of the common factor.

**Corollary.** Stage 1's registered prediction L2 is a theorem for every shape of the catalogue: the λ₂ eigenspace has polynomial
degree exactly e_{r′}, with energy in exactly the layers e₁, …, e_{r′}. This includes the omnitruncated 24-cell (degree 7).

## What is verified where

| part | how |
|---|---|
| Theorem A, Solomon's theorem, averaging, Schur orthogonality | on paper (the note; Solomon 1963) |
| the Vandermonde facts of Proposition A, the parity lemma | Lean 4 with mathlib, no sorry, checked by the kernel and nanoda (check.sh, 26 theorems) |
| Proposition B, Proposition C, the F4 flip | exact arithmetic (scripts/exponent_law_certify.py; data/symmetry/exponent_law_certificates.json) |
| the energy profiles themselves | stage 1's floating-point data, which agree |

## Update, later on 2026-12-14: beyond the catalogue

docs/symmetry/exponent-law-all-report.md checks every ring set of the exceptional groups (482) and of A, B and D up to rank 9
(3,020), at equal ring values and unit weights, with no corner limit.
- **Where it holds.** The law holds as stated in every ring set of E6, F4, H3 and H4, in all but three of E7 and E8, and in 3,003
  of the 3,020 classical ring sets.
- **(GP) can fail on a whole face.** E7 ringed at 1, 2, 3, 5 (J = 3A1): the gradients gain rank at degrees 2, 6, 8, 12 (F4's
  degrees), not at E7's 2, 6, 8, 10. The slowest vibration then has degree 11. The theorem above is unaffected. In general e_k must
  be read as the jump points of G_t, which equal the H-even exponents exactly when (GP) holds.
- **Unit weights can empty layers.** In 14 multi-orbit shapes S·(2m) ∝ 1 holds exactly, so the coordinates themselves are the
  slowest vibration. Four more shapes lose a single middle layer. Part (3), every layer for weights outside a thin set, is
  unaffected.

