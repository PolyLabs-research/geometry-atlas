# Type D, stage 6: the lattice law for Shoji's modules. Report

2026-12-15. Michael: "Great job, continue to push". Predictions: docs/symmetry/typeD-6-predictions.md (commit 28194d1).

**Records**
- **Script:** scripts/typeD_stage6.py, with steps `run 0`, `run 1` (one prime each, side by side) and `judge`.
- **Data (data/symmetry):**
  - typeD6_p0.json, typeD6_p1.json: per ν and prime, every orbit's closure dimensions by piece, the failures of each check (none),
    and R1;
  - typeD6.json: the judgement, with per ν the modules' dimensions, the graded pieces and the covers;
  - logs typeD6_p0_run.log, typeD6_p1_run.log, typeD6_judge_run.log.
- **Cost:** about 11 minutes per prime, on two cores with the heat guard.

## Result: all three held

| | Check | Prediction | Result |
|---|---|---|---|
| K1 | f_η ∈ H^ξ exactly when ξ < η, every ordered pair of distinct orbits | holds in all 11,248 | **held**: 11,248 of 11,248 |
| K2 | dim(H^ξ + H^η) = dim H^ξ + dim H^η − dim H^{ξ∨η} in every piece, incomparable pairs | holds for all 808 | **held**: 808 of 808 |
| K3 | inclusion–exclusion over joins in every piece, antichains of size three or four | holds for all 182 | **held**: 182 of 182 |

**Domain.** All 81 ν ⊢ n with 2 ≤ n ≤ 11 and |Y| ≤ 840 (849 orbits, odd and even n). Both primes agree everywhere. Every root
product f_ξ lies in H^{(∅;ν)}, so K2 and K3 were computed in its coordinates.

**What this says.** On every Ξ(ν) tested, ξ ↦ H^ξ is an order-reversing embedding:
- Going up the lattice, Shoji's modules become quotients of one another: R^η is a quotient of R^ξ exactly when ξ ≤ η.
- Two of the H^ξ meet exactly in the harmonics of the join.
- Sums over antichains obey inclusion–exclusion over joins.

Stage 5's join rule is the case where the antichain is the set of a half orbit's maximizers M(ν). The law itself does not mention
half orbits: it is about Shoji's modules alone. As before, the closures were computed without Kato's theorem.

## R1: the graded pieces

**Definition.** G_ξ = H^ξ / Σ_{η covers ξ} H^η. Read after the run, on all 81 ν:
- **The pieces add up to the bottom.** Σ_ξ dim G_ξ = dim H^{(∅;ν)} = 2^n |Y|, the type-B orbit ring with no zero coordinate.
- **Swap symmetry.** dim G_{(λ′;μ′)} = dim G_{(μ′;λ′)}, with no exception. For example, ν = (3,1) gives 8, 14, 10, 10, 14, 8 from
  (∅;31) up to (31;∅).

**ν = (n), a chain, is completely explained.**
- H^{(a; n−a)} is exactly the span of the squarefree monomials x^S with |S| ≤ n − a. This was checked piece by piece for n = 2 to 11.
- So G_{(a; n−a)} is spanned by the x^S with |S| = n − a, and dim G = C(n, a). Also dim R^{(a; n−a)} = Σ_{b≥a} C(n, b).
- One basis, the squarefree monomials, is adapted to every H^ξ at once: x^S sits at the level (n − |S|; |S|).
- That makes the lattice law automatic for ν = (n). H^ξ ∩ H^η is spanned by the monomials at or above both levels, which are those at
  or above the join.

**General ν is not that simple.** For ν = (3,1), the four middle pieces have dimensions 14, 10, 10, 14. A split of the permutation
module by how S meets the blocks would give 12 each. So the pieces are not simply sorted by sign pattern.

## What it means

**The law, as tested.** For ν ⊢ n ≤ 11 with |Y| ≤ 840, the harmonics of Shoji's modules of one Jordan type form a distributive
family indexed by Ξ(ν), with the order reversed:
- inclusion follows the order on λ′ (K1);
- intersections are joins (K2);
- sums obey inclusion–exclusion (K3).

**What would prove it.** One basis of H^{(∅;ν)} adapted to every H^ξ at once, with each H^ξ spanned by the basis vectors whose level
is at or above ξ. Such a basis makes K1 to K3 automatic, and is what a distributive family has.
- For ν = (n) the basis is visible: the squarefree monomials.
- For general ν it is not known. The G_ξ count its vectors at each level, and the swap symmetry of their dimensions is a clue.

**What is not shown.**
- K3 checks inclusion–exclusion for the generating family on antichains of up to four elements. It does not check distributivity of
  every sum and intersection built from them.
- Nothing is proved beyond the domain, and everything is exact modulo primes.

**Open:**
- **The adapted basis for general ν.** The characters of the G_ξ would show what each level holds. For example, is G_{(μ′;λ′)} the
  sign-twist of G_{(λ′;μ′)}?
- **A proof of K1** by an explicit derivative identity for a cover of Ξ(ν).
- **Even n below the top degree** (stage 3).


## Update (stage 7, 2026-12-15)

The inclusions of K1 are proved for every n: ξ ≤ η implies f_η ∈ H^ξ, by a derivative identity along covers (typeD-7-report.md). So
H^{ξ∨η} ⊆ H^ξ ∩ H^η always holds, and the whole law holds when Ξ(ν) is a chain. The description of ν = (n) by squarefree monomials is
proved too.
