# Type D, stage 9: the other half of the order law. Predictions

2026-12-15. Michael: "thank you, back to the research". Stage 7 proved: if ξ ≤ η then f_η ∈ H^ξ. Here the converse is proved, so K1 holds
in full for every n. The proof turned up while writing up stage 8, before any code for this step was run.

## Claims

**Setting.**
- On Ξ(ν), every root product f_ξ has y-degree n(λ′) + n(μ′) = n(ν). In the reduced form x^S g(y), y-degree is the degree of g.
- A derivative never raises the y-degree:
  - ∂_{x_i}(x^S g) = x^{S∖i} (1 + 2 y_i ∂_{y_i}) g when i ∈ S, keeping the y-degree;
  - ∂_{x_i}(x^S g) = x^{S∪i} · 2 ∂_{y_i} g when i ∉ S, lowering it by one.

**L (the top y-degree).** Let T^ξ_k be the part of H^ξ with sign pattern S = {1, …, k} and y-degree n(ν). As an S_k × S_{n−k}-module:
- T^ξ_k = 0 for k > |μ′|;
- T^ξ_{|μ′|} = S^{μ′} ⊠ S^{λ′}, the S_k × S_{n−k}-span of f_ξ itself;
- every constituent χ^α ⊠ χ^γ of T^ξ_k has α ⊆ μ′ and γ ⊇ λ′, as Young diagrams.

**Why L holds.**
- At y-degree n(ν), only the first kind of derivative acts.
- So T^ξ_k is spanned by the S_k × S_{n−k}-translates of θ(T^ξ_{k+1}), where θ moves one coordinate from S to its complement.
- θ commutes with S_k × S_{n−k−1}. So T^ξ_k is a quotient of Ind Res T^ξ_{k+1}: the restriction to S_k × S_1 on the sign side, then
  the induction from S_1 × S_{n−k−1} on the other side.
- By the branching rule, each step removes a box from α and adds a box to γ. The claim follows by induction from T^ξ_{|μ′|}.

**K1′ (the other half).** If f_η ∈ H^ξ, then ξ ≤ η.
- f_η has sign pattern of size |μ′(η)| and y-degree n(ν), so it lies in T^ξ_{|μ′(η)|}.
- It spans S^{μ′(η)} ⊠ S^{λ′(η)} there, which must therefore be a constituent.
- By L, μ′(η) ⊆ μ′(ξ) and λ′(η) ⊇ λ′(ξ). The second is ξ ≤ η.

**With stage 7: H^η ⊆ H^ξ if and only if ξ ≤ η, for every n, with no use of Kato's theorem.** In particular ξ ↦ H^ξ is injective.

## Checks

| | Check | Prediction |
|---|---|---|
| Q1 | L's three statements, by characters of the pieces (k, n(ν)) of the closures, on every orbit of stage 8's domain (47 ν, 338 orbits) | hold for all 338 |

## Amendments

Allowed only before the first full run, and recorded here with their reason.
