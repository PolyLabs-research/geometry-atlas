# Type D, stage 8: the graded pieces of the lattice. Report

2026-12-15. Michael: "thank you, back to the research". Predictions: docs/symmetry/typeD-8-predictions.md (commit 173eefe; amendment
A1 in 6564173, before the first run).

**Records**
- **Script:** scripts/typeD_stage8.py. Characters come from traces of S_k × S_{n−k} class representatives on each piece (k, e) of
  the closures, then Clifford theory.
- **Data:** data/symmetry/typeD8.json (per ν and orbit: the character of G_ξ, its dimension, Hilbert series, covers, P1 and P2) and
  typeD8_run.log.
- **Cost:** 17 s.

## Result: all three held

| | Check | Prediction | Result |
|---|---|---|---|
| P1 | ch H^ξ = the exotic row of ξ, computed without Kato | holds for all 333 (A1: n ≥ 3) | **held**: 333 of 333 |
| P2 | the swap twist ch G_{ξ*}(q) = q^{\|λ′\|−\|μ′\|} (ε ⊗ ch G_ξ)(q), every irreducible and degree | holds for all 338 | **held**: 338 of 338 |
| P3 | dim G_{(∅;ν)} = dim G_{(ν;∅)} = 2^{n−ν₁} n!/Π ν_i! | holds for all 47 ν | **held**: 47 of 47 |

**What P1 means.** Kato's theorem, that Shoji's module has the exotic row as its graded character, is now checked directly on every
orbit of Ξ(ν) for n ≤ 8 and |Y| ≤ 420. Earlier stages checked it only at the corners' and the half orbits' modules.

**What P2 means.** Under the swap (λ′; μ′) ↦ (μ′; λ′), the graded pieces are ε-twists of one another, with their top degrees
aligned.
- This explains stage 6's symmetric dimensions.
- For odd n, with the lattice law, it gives a half orbit's harmonics exactly half the bottom's dimension.
- For ν = (n) it is χ^{(a;n−a)} ↔ χ^{(n−a;a)}.
- For ν = (1^n) it is the familiar fact that, as graded modules, the W(B_n) coinvariants are those of W(D_n) plus an ε-twisted
  copy shifted by n. The two coinvariant algebras differ by the factor x₁⋯x_n.

## Reads (not predicted)

**R1: multiplicity.** 262 of the 338 pieces are multiplicity-free. Every piece is multiplicity-free exactly when ν has at most two
rows, or is (a, 1, 1). This holds in all 29 such ν of the domain. Every other ν has at least two pieces with a repeated constituent,
for example (3,2,1), (2,2,2) and every ν with four or more rows.

**R2: what the pieces hold.**
- **ν = (a, 1).** Every piece except the ends is two irreducibles: χ^ξ in degree b(ξ), and one more in degree b(ξ) − 1. The extra one
  is ξ with its second-row box moved to the first row of the other partition. For example G_{(31;1)} = χ^{(3;2)} + χ^{(31;1)} for
  ν = (4,1).
- **The top piece, for any two-row ν = (a, b).** It is exactly

  {χ^{((a+b−t−m, t); (m))} : 0 ≤ t ≤ b, 0 ≤ m ≤ b − t},

  each once, in its own degree b. That held for all 16 two-row ν; for ν = (2,2) it is (4;∅), (3;1), (2;2), (31;∅), (21;1),
  (22;∅). Read that way, the boxes of the second row, t of them, stay in λ′ while m of the first row move to μ′.
- **In general.** The pieces collect terms of the closed form for the bottom, H̃_ν[X + qY; q²], level by level. A complete rule was
  not read off. In ν = (3,2), G_{(21;11)} = χ^{(4;1)} + χ^{(3;11)} + χ^{(3;2)} + χ^{(2;21)} + χ^{(31;1)} + χ^{(21;11)}. These look
  like moves of the second-row boxes between rows and sides, with a factor q² for some moves.

**R3.** The Hilbert series of the pieces are recorded per orbit. By P2, swapped pieces have the same series up to a shift.

## What it means

The pieces of the lattice have a clean outside:
- the right characters (P1);
- an exact duality under the swap (P2);
- the right sizes at the ends (P3).

Their inside, a rule saying which irreducibles each level holds, is clear for two rows and still open in general. That rule is what an
adapted basis would make explicit.

**Next.** Writing up this stage turned up an elementary proof of the other half of K1 (stage 9): f_η ∈ H^ξ only when ξ ≤ η. With
stage 7, K1 is then proved in full.
