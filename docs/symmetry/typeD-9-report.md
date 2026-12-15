# Type D, stage 9: the other half of the order law. Report

2026-12-15. Michael: "thank you, back to the research". Predictions: docs/symmetry/typeD-9-predictions.md (commit 1227d88).

**Records:**
- scripts/typeD_stage9.py;
- data/symmetry/typeD9.json and typeD9_run.log, 12 s.

## Result

| | Check | Prediction | Result |
|---|---|---|---|
| Q1 | lemma L on every orbit of stage 8's domain (47 ν, 338 orbits) | holds for all 338 | **held**: 338 of 338 |

**Theorem (the order law).** For every n, every ν ⊢ n and all ξ, η ∈ Ξ(ν):

H^η ⊆ H^ξ if and only if ξ ≤ η.

So R^η is a quotient of R^ξ exactly when ξ ≤ η, and ξ ↦ H^ξ is an order-reversing embedding of Ξ(ν). The proof is elementary. It uses
neither Kato's theorem nor any geometry.

## The proof

**Setup.**
- Write elements of ℂ[x] in the reduced form x^S g(y), with y_i = x_i². Call the degree of g the y-degree.
- On Ξ(ν), f_ξ has y-degree Σ over columns of C(length, 2) = n(λ′) + n(μ′) = n(ν). That is the same for every ξ, because n(·) is
  linear in the rows and λ′ + μ′ = ν row by row.
- Derivatives never raise the y-degree:
  - ∂_{x_i}(x^S g) = x^{S∖i} (1 + 2y_i ∂_{y_i}) g for i ∈ S;
  - ∂_{x_i}(x^S g) = x^{S∪i} · 2∂_{y_i} g for i ∉ S.

**Lemma L.** Let T^ξ_k be the part of H^ξ with sign pattern {1, …, k} and y-degree n(ν), an S_k × S_{n−k}-module. Then:
- T^ξ_k = 0 for k > |μ′|, and T^ξ_{|μ′|} = S^{μ′} ⊠ S^{λ′};
- every constituent χ^α ⊠ χ^γ of T^ξ_k has α ⊆ μ′ and γ ⊇ λ′.

**Proof of L.**
- **What reaches the top y-degree.** An element of H^ξ is a combination of derivatives of W-images of f_ξ. To stay at y-degree n(ν),
  only derivatives with i ∈ S may act, and each of those shrinks S by one.
- **The two ends.** So nothing at y-degree n(ν) has a sign pattern larger than |μ′|. At |μ′| itself only the W-images of f_ξ with
  that sign pattern occur. Their S_{|μ′|} × S_{n−|μ′|}-span is the Specht module S^{μ′} ⊠ S^{λ′}: the column Vandermondes span it.
- **Going down one step.** T^ξ_k is spanned by the S_k × S_{n−k}-translates of θ(T^ξ_{k+1}), where θ = 1 + 2y_{k+1}∂_{y_{k+1}} moves
  coordinate k + 1 out of S. θ commutes with S_k × S_{n−k−1}. So T^ξ_k is a quotient of
  Ind_{S_k×S_1×S_{n−k−1}}^{S_k×S_{n−k}} Res^{S_{k+1}×S_{n−k−1}}_{S_k×S_1×S_{n−k−1}} T^ξ_{k+1}.
- **Branching.** By the branching rule, each step removes one box from α and adds one box to γ. Induction from S^{μ′} ⊠ S^{λ′}
  gives α ⊆ μ′ and γ ⊇ λ′. ∎

**Proof of the theorem.**
- "If" is stage 7's derivative identity.
- "Only if": suppose f_η ∈ H^ξ, so H^η ⊆ H^ξ. Then f_η has sign pattern of size |μ′(η)| and y-degree n(ν), so it lies in
  T^ξ_{|μ′(η)|}. There it spans S^{μ′(η)} ⊠ S^{λ′(η)}, which is irreducible and so a constituent of T^ξ_{|μ′(η)|}.
- By L, λ′(η) ⊇ λ′(ξ), that is, ξ ≤ η. ∎

## What it means

**Proved for every n:**
- the order part (K1) of stage 6's lattice law, in both directions;
- H^{ξ∨η} ⊆ H^ξ ∩ H^η (stage 7);
- the whole law when Ξ(ν) is a chain (stage 7).

**Still open:** the rest of K2, that the intersection is no bigger than H^{ξ∨η}, and K3, inclusion–exclusion. Together they are
distributivity.

**What L gives towards them.**
- At the top y-degree, L puts every constituent of H^ξ ∩ H^η inside the range allowed for ξ ∨ η: α ⊆ μ′(ξ) ∩ μ′(η) and
  γ ⊇ λ′(ξ) ∪ λ′(η).
- That is a necessary condition only. Two more facts would give K2 at the top y-degree:
  - L is sharp: T^ζ_k contains every constituent of the bottom's T_k in that range;
  - the bottom's T_k is multiplicity-free.
  Neither is shown here.
- Stage 8 found the graded pieces multiplicity-free exactly for ν with at most two rows, or ν = (a, 1, 1). A proof of K2 along this
  line would have to handle the lower y-degrees too, and the repeated constituents of the other ν.
