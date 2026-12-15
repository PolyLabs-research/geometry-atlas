# Type D, stage 14: beyond two rows, how Shoji's modules cut repeated labels. Predictions

2026-12-15. Michael: "great work, continue" (to: beyond two rows, data first, starting where the bottom repeats a label).

## Why

Stages 10 to 13 proved the lattice law for two-row ν from one fact: the bottom H^{(∅;ν)} is graded multiplicity-free. So every H^ξ
is a set of labels, and every label has a level.

Beyond two rows the bottom can hold a label χ = χ^{(α;β)} several times, say m times, in one degree d. Each H^ξ then meets that
isotypic component in χ ⊗ U_ξ, for a subspace U_ξ of the multiplicity space ℂ^m. This stage asks how the U_ξ cut ℂ^m.

## The test

**The setting.** Inside ℂ^m:
- U_{(∅;ν)} = ℂ^m;
- U_η ⊆ U_ξ whenever ξ ≤ η (stages 7 and 9).

**The fact.** For each ξ, choose a complement Q_ξ of Σ_{η>ξ} U_η inside U_ξ.
- Working down from the top, U_ξ is spanned by the Q_η with η ≥ ξ. So the Q_ξ together span ℂ^m, and Σ_ξ dim Q_ξ ≥ m.
- Equality holds exactly when the chosen vectors form a basis adapted to every U_ξ, that is, when the family is distributive.
- Then each basis vector, a copy of χ, has a level: the largest ξ with the copy in U_ξ.

**The test.** dim Q_ξ is the multiplicity of χ in degree d in the graded piece G_ξ = H^ξ / Σ_{η covers ξ} H^η. Summing over labels and
degrees:
- Σ_ξ ch G_ξ ≥ ch H^{(∅;ν)}, coefficient by coefficient;
- equality holds exactly when every repeated label's copies have levels.

When it holds, the levels of the m copies are read off the pieces: ξ occurs as often as χ occurs in degree d in G_ξ.

**Beyond the computed range.** Suppose the lattice law holds, meaning K1 to K3 for every antichain.
- Then ch G_ξ = g(ξ) := Σ_{η≥ξ} μ(ξ, η) ch H^η, with μ the Möbius function of Ξ(ν).
- With Kato's theorem, ch H^η is the exotic row of η. So g(ξ) can be computed from the exotic Kostka table alone, for every ν with
  n ≤ 10. Closures reach only |Y| ≤ 840 (stage 6).
- A negative coefficient in some g(ξ) would refute the lattice law for that ν.

**Timing, stated plainly.** This file was registered before any code for this stage was written.
- **Data seen:** layouts only. These were the keys of data/symmetry/typeD8.json, one record of it (the bottom piece of ν = (2,1,1),
  whose Ξ(ν) is a chain, so the test holds there automatically), and the layouts of the exotic row files.
- **Data not yet made:** the n = 10 table will be made after registration, by scripts/exotic_rows_modp.jl in allrows mode.

## Domains

- **D8.** Stage 8's 45 ν with 3 ≤ n ≤ 8 and |Y| ≤ 420: 333 orbits, of which 24 ν have three or more rows. The pieces G_ξ there were
  computed from the closures as true quotients, without Kato's theorem. Stage 8's P1 matched every ch H^ξ there with its exotic row.
- **D10.** All 135 partitions ν of n with 3 ≤ n ≤ 10, and every ξ ∈ Ξ(ν).
  - The exotic rows are Chevie's Lusztig–Shoji algorithm, interpolated mod p as in scripts/exotic_rows_modp.jl.
  - n ≤ 9 comes from data/symmetry/exotic_rows_all9.json, and n = 10 from the new run.

## Checks

| | Check | Prediction |
|---|---|---|
| E1 | Σ_ξ ch G_ξ = ch H^{(∅;ν)} in every label and degree, so every repeated label's copies have levels | holds in all 45 ν of D8 |
| E2 | each computed ch G_ξ equals g(ξ) | holds for all 333 orbits of D8 |
| E3 | every coefficient of g(ξ) is ≥ 0 | holds for every ξ of every ν in D10 |
| E4 | g(ξ*) = q^{\|λ′\|−\|μ′\|} ε ⊗ g(ξ), with ξ = (λ′; μ′) and ξ* = (μ′; λ′): stage 8's P2, as an identity of exotic rows | holds for every ξ of every ν in D10 |
| E5 | every coefficient of every g(ξ) of ν is ≤ 1 exactly when ν has at most two rows or ν = (a, 1, 1). This is stage 8's read R1, tested out of sample for n = 9 and 10 | holds for all 135 ν of D10 |

**Reads (not predicted).**
- **R1.** Where the bottom first repeats a label, and how often (D10).
- **R2.** The levels of the copies of each repeated label: from the computed pieces in D8, and from g in D10, assuming the lattice
  law.
- **R3.** Whether the copies of one label in one degree have distinct levels, and whether those levels are comparable (D10).

## Amendments

Allowed only before the first full run, and recorded here with their reason.
