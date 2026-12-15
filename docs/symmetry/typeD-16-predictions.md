# Type D, stage 16: the route rule for ν = (a, 1, 1), proved, and the lattice law for this family. Predictions

2026-12-15. Michael: "wow, amazing work, continue". Stage 15 found the route rule and tested it out of sample (12,060 cases, n ≤ 12).
Here it is proved for every a, without Kato's theorem, and the lattice law for every (a, 1, 1) follows. The proof was worked out on
paper before any code for this stage was written. The checks run its model and its tables.

## Statement

**Notation.**
- ν = (a, 1, 1) and n = a + 2. Orbits are written (t, s), with λ′ = (t + s, t, t), as in stage 15.
- A label χ = χ^{(α;β)} of the bottom sits at y-degree e, with multiplicity m.
- R(χ; t, s) is the number of routes, the types of stage 15's table that fit χ:
  - the types come from the t column of the table at degree e;
  - α/γ_O and β/γ_S are horizontal strips;
  - |β| − |γ_S| ≤ a − 1 − s.

**Theorem.** For every a, every label χ and every orbit (t, s): [H^{(t,s)} : χ] = min(m, R(χ; t, s)).

**Corollary.** For every a, the modules H^ξ, ξ ∈ Ξ((a, 1, 1)), satisfy the whole lattice law:
- H^η ⊆ H^ξ exactly when ξ ≤ η;
- H^ξ ∩ H^η = H^{ξ∨η};
- sums obey inclusion–exclusion over joins.

Every repeated label has two copies, at the levels where R first reaches 1 and 2.

## Proof, Steps 0 to 2

**Notation.**
- S = [k] is the sign set, O = [n] ∖ S, and l = n − k.
- Elements are written x^S g(y), with y_i = x_i².
- θ_i = y_i ∂/∂y_i, and Θ_A = Π_{i∈A} (1 + 2θ_i). Θ_A is invertible: it multiplies the monomial y^c by Π_{i∈A} (1 + 2c_i).

**Step 0: products.** As in stage 12, H^{(t,s)} is the W-span of products h_C · Π_m h_m.
- h_C lies in the harmonics of B₃ (t = 0) or D₃ (t = 1) on a triple C.
- h_m is x_m or 1 for the a − 1 − s singletons of μ′, and 1 for the s singletons of λ′.

**Step 1: a model in each degree.**

(a) **The triple, type B.**
- On the triple's B₃-harmonics, ∂/∂x_i with i ∈ S_C sends x^{S_C} g to x^{S_C∖i} (1 + 2θ_i) g. It keeps the y-degree and is
  injective.
- Stage 15's table shows that all pieces of one y-degree have the same dimension.
- So the piece with sign set S_C and y-degree e is x^{S_C} Θ_{C∖S_C}(Ω_e(C)), where Ω_e(C) is the y-part of the all-sign piece.

The all-sign pieces, computed directly:
- **Ω_3** = ⟨V⟩, with V = (y_p − y_q)(y_p − y_r)(y_q − y_r).
- **Ω_2** = ⟨w_p, w_q, w_r⟩, with w_p = (1/2)·∂²(x_p x_q x_r V)/∂x_p², divided by x_p x_q x_r. This is (3 + 2θ_p)∂V/∂y_p
  = (y_q − y_r)(10 y_p − 3y_q − 3y_r), and w_p + w_q + w_r = 0.
  - The all-sign piece of degree 2 is reached from the generator only through ∂²/∂x_p².
- **Ω_1** is the span of the differences y_p − y_q. One checks (3 + 2θ_i)(3 + 2θ_j) ∂²V/∂y_i∂y_j ∝ y_i − y_j, and
  (3 + 2θ_i)(5 + 2θ_i) ∂²V/∂y_i² ∝ y_j − y_k.
- **Ω_0** is the constants.

(b) **The triple, type D.** The D₃-pieces are subspaces of these, stable under S_{S_C} × S_{C∖S_C}. Restricted to that group, Ω_e is
multiplicity-free. So each D₃-piece is the sum of the isotypic parts named in the D₃ column. Write j = |C ∩ S|:
- e = 3: only j = 0, giving ⟨V⟩.
- e = 2:
  - j = 1 gives ⟨w_p⟩, with p the sign coordinate; this is the part antisymmetric in the two outside coordinates;
  - j = 0 gives all of Ω_2.
- e = 1:
  - j = 2 gives ⟨y_p − y_q⟩, with p, q the two sign coordinates;
  - j = 1 and j = 0 give all of Ω_1.
- e = 0: constants for j ≤ 2.

(c) **The model.** A product h_C · x^T with S_C ∪ T = S equals x^S Θ_O(q), with q ∈ Q_t(C, e) the y-part above. This holds because
Θ_i acts trivially on polynomials free of y_i, and C ∖ S_C = C ∩ O. The free sign coordinates T must be μ′-singletons. Hence:

H^{(t,s)}_{S,e} = x^S · Θ_O(M_{t,s}), with M_{t,s} = Σ_{C : j(C) ∈ J} Q_t(C, e)

and J = {j : j ≤ k, 3 − j ≤ l, k − j ≤ a − 1 − s}. Θ_O is invertible and commutes with S_k × S_l. So
[H^{(t,s)} : χ] = [M_{t,s} : S^β ⊠ S^α], and the bottom is M_{0,0}, the sum over every triple.

**Step 2: the upper bound.** For each j ∈ J, the triples with |C ∩ S| = j form one S_k × S_l-orbit. Their span is the image of
⊕_γ Ind(γ_S ⊠ 1) ⊠ Ind(γ_O ⊠ 1), over the types γ of Q_t at that j. By Pieri's rule each summand contains S^β ⊠ S^α at most once,
and exactly when β/γ_S and α/γ_O are horizontal strips. So [M_{t,s} : χ] ≤ R. Also [M_{t,s} : χ] ≤ m, since M_{t,s} lies in the
bottom.

## Proof, Step 3: the lower bound

**The approach.** For each label χ and each j, write M^{(j)} for the span over triples with |C ∩ S| = j. We exhibit vectors of
M^{(j)} with nonzero χ-components and, where m = 2, two independent ones. A χ-component is tested with highest-weight vectors:
- antisymmetrise two sign coordinates s₁, s₂ for a standard factor on S, and two outside coordinates o₁, o₂ on O;
- average over the remaining coordinates.

All coefficients below are in normalised averages, so they do not depend on k or l. Each vector uses only coordinates that exist
whenever its configuration of the triple does.

**The bottom's labels** come from the type-A module of ν, R_ν(e), restricted to S_k × S_l (stage 10's T, from the first note):
- e = 0: s_(n);
- e = 1: s_(n−1,1);
- e = 2: s_(n−1,1) + s_(n−2,2);
- e = 3: s_(n−2,1,1).

For k, l ≥ 4 they are:
- e = 0: ((l);(k));
- e = 1: A1 = ((l);(k−1,1)), B1 = ((l−1,1);(k)), C1 = ((l);(k));
- e = 2, with m = 2: T2 = ((l);(k)), A2 = ((l);(k−1,1)), B2 = ((l−1,1);(k)); with m = 1: D2 = ((l−1,1);(k−1,1)), E2 = ((l);(k−2,2)),
  F2 = ((l−2,2);(k));
- e = 3, all with m = 1: A3 = ((l);(k−2,1,1)), B3 = ((l);(k−1,1)), C3 = ((l−1,1);(k)), D3 = ((l−1,1);(k−1,1)),
  E3 = ((l−2,1,1);(k)).

For k ≤ 3 or l ≤ 3 the shapes degenerate and some multiplicities drop to 1. The same vectors apply, because each needs only the
coordinates its route needs.

**e = 0.** M^{(j)} is the constants for every allowed j: j ≤ 3 for B, j ≤ 2 for D. The routes are the types (3−j; j), one per
allowed j. So [M : χ] = [J_t ≠ ∅] = min(1, R).

**e = 1.** M^{(j)} is spanned by differences inside the triples:

| j | B | D |
|---|---|---|
| 3 | within S | — |
| 2 | within S and across | within S only |
| 1 | across and within O | across and within O |
| 0 | within O | within O |

- Within-S differences carry A1, within-O differences carry B1, and across differences carry A1, B1 and C1.
- The route counts are:
  - R_B(A1) = [3] + 2[2] + [1] and R_D(A1) = [2] + [1];
  - R_B(B1) = [0] + 2[1] + [2] and R_D(B1) = [0] + 2[1];
  - R_B(C1) = [2] + [1] and R_D(C1) = [1].

  Here [j] means j ∈ J.
- In every case, [M : χ] = 1 exactly when R ≥ 1.

**e = 2.** M^{(j)} is spanned by the vectors u_{p;q,r} = −3(y_q² − y_r²) + 10 y_p (y_q − y_r) (= w_p) on the allowed triples. For D:
- at j = 1, only u with p the sign coordinate;
- at j = 0, everything.

Each u is antisymmetric in q and r.

*T2 = ((l);(k)), m = 2.* Average over S_k × S_l, in the coordinates p̄₂(S), ē₂(S), p̄₂(O), ē₂(O) and c̄, the averages of y_s², y_s y_s′,
y_o², y_o y_o′ and y_s y_o.
- A vector u whose q and r lie in the same block averages to 0.
- The others give two vectors:
  - from j = 2 (p, q ∈ S, r ∈ O): v₂ = −3p̄₂(S) + 3p̄₂(O) + 10ē₂(S) − 10c̄;
  - from j = 1 (q ∈ S, p, r ∈ O): v₁ = −3p̄₂(S) + 3p̄₂(O) + 10c̄ − 10ē₂(O).
- v₁ and v₂ are independent. The D-vectors give 0.
- So [M : T2] = [2] + [1] = R_B and 0 = R_D.

*A2 = ((l);(k−1,1)), m = 2.* Antisymmetrise s₁, s₂ and average the rest, in the basis
a = y_{s₁}² − y_{s₂}², b = (y_{s₁} − y_{s₂}) ȳ_{S∖{s₁,s₂}}, c = (y_{s₁} − y_{s₂}) ȳ_O.

| j | B | D |
|---|---|---|
| 3 | d₃ = (−3, 10, 0), from q = s₁, r = s₂, p ∈ S | — |
| 2 | d₃ (q = s₁, p ∈ S, r ∈ O) and d′ = (−3, 0, 10) (q = s₁, r = s₂, p ∈ O) | — |
| 1 | d′ (q = s₁, p, r ∈ O) | 0 (the D-vector is antisymmetric in two outside coordinates) |
| 0 | 0 | 0 |

d₃ and d′ are independent. So the rank over J is min(2, [3] + 2[2] + [1]) = min(2, R_B), and R_D = 0.

*B2 = ((l−1,1);(k)), m = 2.* This is the mirror, in a′ = y_{o₁}² − y_{o₂}², b′ = (y_{o₁} − y_{o₂}) ȳ_{O∖{o₁,o₂}},
c′ = (y_{o₁} − y_{o₂}) ȳ_S. The contributions are:
- j = 0: d₃′ = (−3, 10, 0)′;
- j = 1 (B): d₃′ and d″ = (−3, 0, 10)′;
- j = 1 (D): d″, from u with p ∈ S, q = o₁, r = o₂;
- j = 2: d″;
- j = 3: 0.

So the rank over J is min(2, [0] + 2[1] + [2]) = min(2, R_B) for B, and min(2, [1] + [0]) = R_D for D.

*The single labels at e = 2.*
- **D2.** The test vector is (y_{s₁} − y_{s₂})(y_{o₁} − y_{o₂}). It is hit by every u with an across product: B at j = 1, 2 and D at
  j = 1. R_B = 2[2] + 2[1] and R_D = [1].
- **E2.** This needs a product of two sign coordinates. B gives it at j = 3, 2; D never does. R_B = [3] + [2] and R_D = 0.
- **F2.** This needs a product of two outside coordinates. B gives it at j = 1, 0. D gives it only at j = 0, since the D-vector at
  j = 1 has no y_q y_r term. R_B = [1] + [0] and R_D = [0].

**e = 3.** M^{(j)} = ⟨V(C)⟩ for B at every j, and for D only at j = 0. V(C) is antisymmetric in its sign coordinates and in its
outside ones.
- **A3** needs an alternant in three sign coordinates.
  - j = 3 gives it.
  - So does j = 2: the S-cubic part (y_s − y_{s′}) y_s y_{s′} of V(s, s′, o), alternated over a third sign coordinate, is
    2V(s, s′, s″).
  - j ≤ 1 has S-degree ≤ 2, so it cannot.
  - R_B = [3] + [2].
- **B3** comes at j = 2, from the part (y_s − y_{s′}) y_o² of V(s, s′, o), averaged over O. The other j fail:
  - at j = 3 the V's span the Specht module of shape (k−2,1,1);
  - at j = 1, V is antisymmetric in two outside coordinates;
  - at j = 0 there is no sign coordinate.

  R_B = [2].
- **C3** is the mirror of B3, at j = 1. R_B = [1].
- **D3** comes at j = 2 from −(y_s² − y_{s′}²) y_o, and at j = 1 symmetrically. R_B = [2] + [1].
- **E3** is the mirror of A3, at j = 0, 1. R_B = [0] + [1] and R_D = [0].
- All other D counts are 0, matching that D has only j = 0 at e = 3.

In every case [M_{t,s} : χ] ≥ min(m, R). With Step 2, this proves the theorem. ∎

## Proof of the corollary

- **The levels.** A copy of χ lies in H^{(t,s)} exactly when some route of type t has j ≥ k − (a − 1 − s). So the orbits holding r
  copies are {(t, s) : s ≤ a − 1 − k + j_t^{(r)}}, with j_t^{(r)} the r-th largest j among χ's t-routes.
- **Closure under joins.** The join of (0, s₀) and (1, s₁) is (1, max(s₀ − 1, s₁)). So these sets are closed under joins exactly
  when j_D^{(r)} ≥ j_B^{(r)} − 1 whenever both exist.
- **The tables give it.** j_B − j_D is always 0 or 1. For example:
  - L0, A1, B1, C1, B2, D2, F2 and E3 have j_B − j_D = 1, or 0 when k is small;
  - for B2's second copy, j = 1 against j = 0.
- **Conclusion.** Each family U_ξ is then a chain {ℂ^m, a line, 0}, and so distributive. That gives K2 and K3 for every set of
  orbits. ∎

## Checks

| | Check | Prediction |
|---|---|---|
| Z1 | Step 1's model equals the closures: for a = 2 to 10 (n ≤ 12), every orbit, k and e, the y-part of H^{(t,s)}_{[k],e} equals Θ_O(M_{t,s}) | equal in every case |
| Z2 | the theorem in the model, by characters: every label of M_{0,0} and every orbit, a = 2 to 14 (n ≤ 16) | holds in every case |
| Z3 | Step 3's e = 2 tables: for T2, A2 and B2, the rank of the label's part of each single M^{(j)}, B and D, at 3 ≤ k, l ≤ 6 | as in the tables |
| Z4 | the corollary in the model: every label's copy levels form principal down-sets (j_D^{(r)} ≥ j_B^{(r)} − 1), a = 2 to 14 | holds for every label |

## Amendments

Allowed only before the first full run, and recorded here with their reason.
