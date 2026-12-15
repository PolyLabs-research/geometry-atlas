# Type D, stage 14: beyond two rows, how Shoji's modules cut repeated labels. Report

2026-12-15. Michael: "great work, continue". Predictions: docs/symmetry/typeD-14-predictions.md (commit 354bfbb).

**Records:**
- scripts/typeD_stage14.py; data/symmetry/typeD14.json and typeD14_run.log (1.3 s).
- **The n = 10 exotic table:** data/symmetry/exotic_rows_all10.json and exotic_rows_all10_run.log. It was made after registration
  by scripts/exotic_rows_modp.jl in allrows mode. B10 has 481 characters, took 224 s, and had no check failures. Its rows for n ≤ 9
  equal those of exotic_rows_all9.json exactly.
- **Reads, run after the checks:** scripts/typeD_stage14_reads.py and data/symmetry/typeD14_reads.json.

## Result: all held

| | Check | Prediction | Result |
|---|---|---|---|
| E1 | the computed pieces sum to the bottom, Σ_ξ ch G_ξ = ch H^{(∅;ν)} (stage 8's range, without Kato's theorem) | all 45 ν | **held**: 45 of 45 |
| E2 | each computed piece is the Möbius sum g(ξ) of exotic rows | all 333 orbits | **held**: 333 of 333 |
| E3 | every Möbius sum g(ξ) is ≥ 0, for every ν with 3 ≤ n ≤ 10 | all 135 ν | **held**: 135 of 135, 1,207 orbits |
| E4 | the swap twist g(ξ*) = q^{\|λ′\|−\|μ′\|} ε ⊗ g(ξ), same range | all 135 ν | **held**: 135 of 135 |
| E5 | every piece of ν is multiplicity-free exactly when ν has at most two rows or is (a, 1, 1) | all 135 ν | **held**: 135 of 135 |

## What E1 means: the whole lattice law on stage 8's range, every antichain

**The argument.** Take a label χ in degree d with multiplicity m, and the subspaces U_ξ of its multiplicity space ℂ^m. Choose a
complement Q_ξ of Σ_{η>ξ} U_η inside each U_ξ.
- **The Q_ξ always span ℂ^m.** By E1 their dimensions add up to m, so they form a basis.
- **Each basis vector in Q_ξ lies in U_ζ exactly when ζ ≤ ξ.** U_ζ is spanned by the vectors of the Q_η with η ≥ ζ, and the
  vectors are independent. So the vector's membership set is the principal down-set of ξ, and ξ is its level.
- **Hence, in every isotypic component:**
  - U_ξ ∩ U_η = U_{ξ∨η};
  - every sum obeys inclusion–exclusion over joins, for every set of orbits.
- **The converse.** The lattice law gives E1 back, by Möbius inversion.

**The equivalence.** Given the order law (stages 7 and 9), the lattice law for ν is equivalent to one identity:

Σ_ξ ch G_ξ = ch H^{(∅;ν)}.

The left side is never smaller than the right. So the law is equivalent to the single inequality Σ_ξ dim G_ξ ≤ |X| = 2^n n!/Π ν_i!.

**What holds on stage 8's range.** The identity held for all 45 ν there (n ≤ 8, |Y| ≤ 420), without Kato's theorem, and 24 of those ν
have three or more rows. For each of them:
- the bottom splits into irreducible copies, each with a level;
- H^ξ is the sum of the copies of level at least ξ.

This is the structure two rows had, with labels replaced by copies. It strengthens stage 6 on this range: there, inclusion–exclusion
was checked only on antichains of size 3 and 4.

## What E3 to E5 mean: n ≤ 10

These use Kato's theorem to read each exotic row as ch H^ξ.
- **E3.** If the lattice law holds, g(ξ) = ch G_ξ ≥ 0. A negative coefficient anywhere would have refuted the law for that ν. None
  appeared in any of the 135 ν with n ≤ 10. That includes shapes far beyond the closures' reach, such as (4,3,2,1) with |Y| = 12,600.
- **E4.** The swap twist is an identity of exotic rows for every ν with n ≤ 10. With the lattice law, it is the twist of the graded
  pieces. Stage 8 computed that twist for n ≤ 8, and stage 13 proved it for two rows.
- **E5.** Stage 8's read holds out of sample, for n = 9 and 10.

## Reads (not registered)

**R1: repeats start at three rows.**
- For every ν with 4 ≤ n ≤ 10, the bottom repeats a label exactly when ν has at least three rows.
- That covers 102 of 103 such ν. The exception is (1, 1, 1), at n = 3. None of the 32 one- or two-row ν repeat one.
- The first repeats are at n = 4, in (2,1,1) and (1,1,1,1). So "beyond two rows" is exactly "with repeated labels".

**R2: what the levels look like.** For ν = (2,1,1), Ξ(ν) is the chain (∅;211) < (1;111) < (111;1) < (211;∅). Its three repeated labels
each have two copies:
- χ^{(21;1)} in degree 5, with copies at (111;1) and (211;∅);
- χ^{(2;2)} in degree 6 and χ^{(1;21)} in degree 7, each with copies at (∅;211) and (1;111).

**R3: how the copies spread.** From the Möbius sums, n ≤ 10, there are 121,953 repeated (label, degree) pairs, with 2,778,519
copies.
- **One level:** all copies of the label sit at one level in 30,794 pairs (25%).
- **Several levels:** the rest spread over 2 to 11 levels.
- **Distinct levels:** each copy sits at its own level in 11,915 pairs.
- **Comparable levels:** the levels are pairwise comparable in 108,941 pairs (89%).
- **The first incomparable case** is ν = (3,2,1). There χ^{(3;3)} in degree 7 has one copy at ((1,1,1);(2,1)) and one at
  ((2,1);(1,1,1)). Neither copy lies in the join's module.

**R4: the family (a, 1, 1).** For a = 2 to 8 there are 84 repeated labels.
- Each has exactly two copies.
- The two copies sit at adjacent levels: the same choice for the size-3 column, and one singleton column apart.

## What it means

**Beyond two rows, the lattice has the same shape, with copies in place of labels.**
- **Computed:** without Kato's theorem, for n ≤ 8.
- **Necessary conditions:** they hold to n = 10.

**Why the two-row proof does not carry over.** It treated labels one by one, and from three rows on, labels repeat.

**A reformulation that may help a proof.** The law is equivalent to one inequality, Σ_ξ dim G_ξ ≤ |X|. Equivalently, it is enough to
bound each graded piece above by its Möbius sum.

**Next: the family (a, 1, 1).** It is the natural first family beyond two rows:
- its pieces are multiplicity-free;
- its repeated labels come in pairs one singleton column apart;
- its lattice is a strip, as for two rows.

To find which copy goes where, the data comes first. Then a level rule, then a proof, as stages 10 to 13 did for two rows.
