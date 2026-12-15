# Type D, stage 19: one level for every copy. Predictions

2026-12-15. Michael: "great work, can we explain the remained for the other shapes?"

**Where things stand.**
- Stage 17's route count min(m, R) is exact for two rows and (a, 1, 1). It holds in only 79–88% of cases for hooks, distinct long
  columns and repeated long columns.
- Stage 18 found that the losses are relations among placed products: kills inside a block and overlaps between blocks.
- This stage asks for a rule that predicts every count, not just the losses.

## What the literature gives

Two papers were read for this stage:
- Achar–Henderson, "Orbit closures in the enhanced nilpotent cone" (Adv. Math. 219, 2008), arXiv:0712.1079;
- Liu–Shoji, "Double Kostka polynomials and Hall bimodule" (2015), arXiv:1501.05996.

What they give:
- **An exact formula, but not a combinatorial one.**
  - Achar–Henderson's Proposition 5.8 with Theorem 5.2 builds ch H^ξ from the x-stable subspaces W that contain the vector v, for
    (v, x) in the orbit ξ. Each W contributes a product of two type-A modules, one from x on W and one from x on V/W, weighted by a
    point count.
  - Stage "exotic proof 2" checked this at v = 0, and at 38 other orbits by counting subspaces over 𝔽₂, 𝔽₃ and 𝔽₅.
  - The weights are polynomials, often with negative coefficients, so they do not count copies.
- **A charge formula for the bottom only.** Liu–Shoji's Theorem 3.12 covers the orbit (∅; ν):
  - one copy of χ^{(α;β)} for every semistandard bitableau of shape (α; β) and content ν;
  - its degree is |β| + 2(n(ν) − charge).
- **Labels with no sign part.** Achar–Henderson's Corollary 5.3 says that χ^{(α;∅)} occurs equally in every orbit of one Jordan
  type.
- **Nothing more general.** Neither paper gives or conjectures a positive formula for the other orbits. Liu–Shoji also note that
  they have no combinatorial proof of Corollary 5.3's second formula.

## The rule (found on a look at n ≤ 7; n ≥ 8 not examined)

**Copies.** Every copy of a label in the bottom is a bitableau T = (T′; T″) of shape (α; β):
- T′ (outside, shape α) and T″ (sign, shape β) are semistandard;
- together they hold ν_i letters i, for each block i of ν.

**Its word and degree.** The reading word is w(T) = w(T′) w(T″), each tableau read row by row from the bottom row up. The degree is
|β| + 2(n(ν) − charge(w(T))). This reading reproduces every bottom with n ≤ 7, 41 of 41.

**Heads and reflections.**
- A head is block 1, or any block j with ν_j < ν_{j−1}.
- The reflection σ_i (Lascoux–Schützenberger) acts on the letters i and i+1 of a word:
  - cancel bracketed pairs "i+1 … i";
  - the rest reads i^r (i+1)^s, and becomes i^s (i+1)^r.
- σ_i keeps the shape of the bitableau (it is the Weyl group action on the crystal B(α) ⊗ B(β)) and swaps how many letters i and
  i+1 there are.

**Block counts.** For a head j:
- apply σ_{j−1}, then σ_{j−2}, …, then σ_1 to w(T). This carries block j's letters to the letter 1;
- N_j(T) is the number of 1s among the first |α| letters, the outside part;
- for j = 1 nothing is applied, so N_1(T) is the number of 1s in T′.

**Single-part orbits.** The vector x^d e_j sits in block j at depth d. It gives the orbit ξ^{(j,d)} with
ξ^{(j,d)}_i = max(min(ν_i, ν_j) − d, 0). Equivalently, the D-type columns are columns d+1 to ν_j of ν.

**The level.** L(T) is the componentwise maximum, over the heads j, of ξ^{(j, ν_j − N_j(T))}.

**The rule.** [H^ξ : χ^{(α;β)}] in degree e is the number of bitableaux T of shape (α; β) and content ν with degree e and L(T) ≥ ξ
(componentwise).

**What the rule says for any orbit.** Since every bipartition (λ; μ) is the orbit λ of the Jordan type λ + μ, the rule reads:

K̃_{(α;β),(λ;μ)}(t) = Σ t^{|β| + 2(n(λ+μ) − charge(T))} over T ∈ SST((α;β), λ+μ) with L(T) ≥ λ.

It contains three known results as special cases:
- at λ = ∅ it is Liu–Shoji's Theorem 3.12;
- for β = ∅ every N_j is ν_j, so the count does not depend on the orbit (Achar–Henderson's Corollary 5.3);
- for α = ∅ every N_j is 0, so only the bottom survives (Liu–Shoji's Proposition 1.11).

**Why it should hold (a heuristic, not a proof).**
- **One part, ungraded.** For v = x^d e_j, the torus that scales the other Jordan blocks fixes v. On the variety of x-stable W ∋ v of
  given types, its fixed points are the coordinate submodules: the bottom a_i of each block i, with a_j ≥ ν_j − d. The variety's
  point count is polynomial (Achar–Henderson). Its value at q = 1 is therefore the Euler characteristic, which is the number of
  fixed points.
  - With Achar–Henderson's formula at t = 1, this gives L3 below: the ungraded count is the number of bitableaux with at least
    ν_j − d letters j outside.
- **One part, graded.** The look found that degrees come out right after the reflections move block j to the front of the alphabet.
  There, block 1's rule ("enough 1s outside") applies.
- **Several parts.** E^x v is the sum of what v's parts generate. So the orbit of v is the join of its parts' single-part orbits. By
  the lattice law, H^{ξ∨η} = H^ξ ∩ H^η.

**What the look tried, n ≤ 7 only (241 orbits, kept as failures).**

| Rule | Orbits right |
|---|---|
| ungraded content counts against Achar–Henderson's solved weights (coordinate W only) | every one-part orbit; 0 of 33 several-part |
| column subwords (the charge split; 3 criteria, 2 split directions, 2 readings) | at most 168 of 241 |
| "at least ξ₁ ones outside", reading w(T′)w(T″) | 127 of 127 first-block orbits; 0 of 73 others |
| later blocks, condition on letter j: reading w(T′)w(T″) / w(T″)w(T′) | 0 of 40 / 14 of 40 |
| later blocks, block j's letter moved first, reflections | 40 of 40 |
| **the level L(T) above** | **241 of 241**, with L2 holding for 79,088 of 79,088 copies |

scripts/typeD_stage19_look.py reproduces this table. It is capped at n ≤ 7.

## Checks (registered before any n ≥ 8 computation)

The data are the exotic rows (Kato's theorem: they are ch H^ξ). They are exotic_rows_all9.json for n ≤ 9 and exotic_rows_all10.json
for n = 10.

| | Check | Prediction |
|---|---|---|
| L1 | the rule reproduces every exotic row: every ν with 8 ≤ n ≤ 10, every orbit ξ ∈ Ξ(ν), every label and degree | holds in every case |
| L2 | the level is consistent: for every head j, depth d and copy T, N_j(T) ≥ ν_j − d exactly when L(T) ≥ ξ^{(j,d)} | holds for every copy |
| L3 | ungraded, one-part orbits (from the torus argument): Σ_e [H^ξ : χ]_e is the number of bitableaux of shape χ with at least ν_j − d letters j in T′, no reflections; every ν with 3 ≤ n ≤ 10 | holds in every case |

**On L1.** It is a genuine test. The look fitted nothing numerically, but it chose among rules using every orbit with n ≤ 7. If L1
fails at n ≥ 8, the failures are the finding.

**Reads (not predicted).**
- **R1: where the remainder sits.** Recompute stage 17's R for every ν with n ≤ 10. For every case where [H^ξ : χ] ≠ min(m, R),
  record:
  - the kind of ν (hook, distinct long columns, repeated long columns);
  - where the orbit's vector sits: the first block, one later block, or several blocks;
  - the shortfall min(m, R) − [H^ξ : χ].
- **R2: the levels.** How copies spread over levels, and how often a copy's level comes from a later block (an N_j with j > 1) rather
  than from the 1s alone.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
