# Proving the exponent law: predictions

2026-12-14. Michael: "agree, 1", meaning prove the exponent law completely (stage 1's L2), then Lean. Written before any code for this
step was run.

## The theorem to prove

Setup:
- W is a finite irreducible reflection group on V = ℝ^d.
- P = conv(W x₀) is a Wythoffian polytope with ringed set R, ring values a_i > 0 and positive edge-orbit weights c.
- H is the group of isometries that normalize W and fix x₀ and c. For the catalogue (uniform, unit weights), H is the group of
  diagram symmetries preserving R.
- The H-even exponents e₁ ≤ e₂ ≤ … are the exponents of the basic invariants fixed by H. Basic invariants can be chosen as
  H-eigenvectors.
- r′ is the number of H-orbits on R.
- G_t is the span of the gradients at x₀ of the H-even invariants of degree at most t+1.
- **(GP):** dim G_{e_k} ≥ k for every k ≤ r′.

**Theorem.** Assume (GP). Then:
- (i) the λ₂-eigenspace consists of restrictions to the corners of polynomials of degree at most e_{r′}, and its energy lies only
  in the layers e₁, …, e_{r′};
- (ii) its energy in layer 1 is positive;
- (iii) for weightings outside a nowhere-dense algebraic subset, its energy is positive in each of those layers, so its degree is
  exactly e_{r′}.

The proof combines four results:
- Theorem A;
- Solomon's theorem (1963): the equivariant polynomial maps are a free module over the invariants, with basis the gradients of the
  basic invariants;
- averaging over W;
- Schur orthogonality: the energy in layer t is the squared projection of p* onto G_t ⊖ G_{t−1}.

Part (ii) holds because p* and x₀ both lie in the open face, so ⟨p*, x₀⟩ > 0. Part (iii) holds because c ↦ p*(c) is a bijection
onto the H-fixed rays of the open face (Prop 4.1(ii)).

**Proposition (types A, B, D, any x₀ in the open face).** (GP) holds. In each type the gradients are odd powers, or for D also the
Pfaffian, whose gradient is e_n(x)/x_j. Their block values form a Vandermonde matrix in the squared block values, after
multiplying by a diagonal matrix.

## What will be checked by computer (exact arithmetic)

All shapes are uniform with unit weights, exactly as in the catalogue.
- **Fields.** Q for types A, D and E; Q(√2) for B and F4; Q(√5) for H3 and H4.
- **Coordinates.** Each point is written by its inner products with the unit simple normals. The reflections are exact matrices.
- **Witnesses for G_t.** The gradients at x₀ of the orbit power sums P_j(x) = Σ_{y∈W x₀} ⟨y, x⟩^j. These are invariant under H
  because the orbit is H-stable.
- **The flag.** If the witnesses reach the largest dimension the exponents allow, min(#{even exponents ≤ t}, r′) at every t ≤ e_{r′},
  then they equal G_t exactly.
- **p\*.** The eigenvector of the smallest eigenvalue of S·D, with D = diag(2m_i), written as a column of adj(tI − S D) in K[t].
- **The test at each layer.** For a basis vector h of G_t ⊖ G_{t−1}, set q(t) = a(t)ᵀ S⁻¹ h ∈ K[t]. If gcd(q, charpoly) = 1 over
  K, then q is nonzero at the eigenvalue. If not, the shared factor's roots are compared with the smallest eigenvalue.

## Predictions

**X1 ((GP) exactly).** In all 373 catalogue shapes, including the exceptional types E6, E7, E8, F4, H3 and H4 that have no general
proof here, the witnesses
reach min(#{even exponents ≤ t}, r′) at every t ≤ e_{r′}.

**X2 (no accidental zeros at unit weights).** In all 373 shapes, every new direction of every layer e₁, …, e_{r′} has q(μ*) ≠ 0.
Together with X1 and the theorem, this proves stage 1's L2, degree and layers, for every catalogue shape.

**X3 (F4's flip).** Exact computation with long-root and short-root power sums shows:
- the F4 diagram flip reverses the degree-6 basic invariant and fixes the degree-8 one;
- so the omnitruncated 24-cell's even exponents begin 1, 7.

This turns stage 1's read result (degree 7) into a proved one.

**X4 (Lean, no sorry).** The Vandermonde lemmas behind the Proposition (types A, B, D) and the parity lemma (an isometry fixing p*
and reversing g gives ⟨p*, g⟩ = 0) compile without sorry. Lean's kernel and nanoda accept them, and the axiom scan shows only the
three standard axioms.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
