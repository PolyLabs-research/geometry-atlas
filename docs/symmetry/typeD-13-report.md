# Type D, stage 13: the swap twist for two-row Jordan types, proved. Report

2026-12-15. Michael: "agree, continue". Predictions: docs/symmetry/typeD-13-predictions.md (commit 6584726). The proof was worked
out on paper and registered with the checks before any code for this stage was written.

**Records:**
- scripts/typeD_stage13.py;
- data/symmetry/typeD13.json and typeD13_run.log: 2.8 s on one core;
- reads, run after the checks: scripts/typeD_stage13_reads.py and data/symmetry/typeD13_reads.json.

## Result: all held

| | Check | Prediction | Result |
|---|---|---|---|
| Y1 | Lemma 2's closed form gives the computed level, every label of stage 10 (36 ν, n ≤ 12) | all 3,563 | **held**: 3,563 of 3,563 |
| Y2 | the twist on computed data: L* is a computed label, in degree deg L + \|λ′\| − \|μ′\|, with computed level ξ* | all 3,563 | **held**: 3,563 of 3,563 |
| Y3 | the combinatorics for every two-row ν with b ≥ 1 and n ≤ 40, from Littlewood–Richardson numbers computed as two-variable Schur products and levels found by search with stage 12's inequalities: (i) Lemma 1, (ii) Lemma 2, (iii) the twist, (iv) corollaries (a)–(d) | every label, every ν | **held**: 400 ν, 1,384,061 labels; 37,188 pairs (α, β) giving 619,847 LR numbers, each 0 or 1 and 1 exactly under Lemma 1 |
| Y4 | corollaries (a)–(d) on stage 10's computed levels | (a)–(c) in 36 ν, (d) in 15 | **held**: 36, 36, 36; 15 of 15 |
| C1 | control: the map without the twist, (α; β) kept | fails in all 36 ν | **failed in all 36**, as predicted: 3,150 of 3,563 labels |

**Reads (not registered, run after the checks).**
- **R1.** Y3's labels, from Schur products, equal stage 10's computed labels set for set in all 36 ν. So the label source of Y3 and the
  closures of stage 10 agree exactly where both exist.
- **R2: planted errors are caught.**
  - The closed form without its "− u" fails Y3(ii).
  - Lemma 1 without u ≤ β₁ − β₂ fails Y3(i).
  - The twist with e* = e fails on 2,356 of 3,563 labels.
- **R3.**
  - All three cases of Step 3 occur often: 407,289, 665,076 and 311,696 labels with n ≤ 40.
  - The involution has 485 fixed points, all with n even: α = β, at a level with |λ′| = |μ′|.

## Theorem

**Setting.** Let ν = (a, b) with a ≥ b ≥ 1 and n = a + b. Write ξ ∈ Ξ(ν) by λ′ = (x, y). Then Ξ(ν) is the strip 0 ≤ y ≤ b,
y ≤ x ≤ y + a − b, and the swap ξ ↦ ξ* is the point reflection (x, y) ↦ (a − x, b − y). A label L = (α; β; e) is χ^{(α;β)} at
y-degree e, in degree |β| + 2e. Put u = e − α₂ − β₂.

**Lemma 1.** (α; β; e) is a label of the bottom exactly when:
- α and β have at most two rows, and |α| + |β| = n;
- 0 ≤ e ≤ b;
- 0 ≤ u ≤ min(α₁ − α₂, β₁ − β₂).

**Lemma 2.** L ∈ H^{(x,y)} exactly when x ≤ α₁ − u and y ≤ b − β₂ − u. So the level of L is

λ′ = (min(α₁, a − β₂) − u, min(α₁, b − β₂) − u).

**Theorem (the swap twist).** For every ξ = (λ′; μ′) ∈ Ξ(ν):

ch G_{ξ*}(q) = q^{|λ′|−|μ′|} (ε ⊗ ch G_ξ)(q).

The bijection behind it is the involution L ↦ L* = (β; α; e + |λ′| − |α|). It sends the labels of level ξ onto those of level ξ*.

**Corollaries, every n.**
- **(a)** Each graded piece is multiplicity-free, even ignoring degrees.
- **(b)** The top piece is χ^{((n−m−r, r); (m))} in degree m + 2r, for r + m ≤ b. The bottom piece is its twist.
- **(c)** Both end pieces have dimension 2^b C(n, b).
- **(d)** For odd n, Σ_{ξ∈M(ν)} H^ξ has exactly half the bottom's dimension.

The proof is in the predictions file, written out in full before the run, and in the third note as Proposition 4.4.

## What it means

**Stage 8's reads become theorems for two rows, for every n.**
- P2, the duality: computed for n ≤ 8 at stage 8, then on computed levels to n = 12 here (Y2), and now proved.
- P3, the end pieces' dimensions.
- R2, the top piece.
- The two-row half of R1: every piece is multiplicity-free.

**The structure is explicit.** For two rows, each label has a level in closed form. The pieces are the label sets of one level. The
swap of the lattice acts on labels as one explicit involution, which exchanges the two parts of the label and moves its y-degree by
|λ′| − |α|.

**Half orbits.** For odd n and two-row ν, the ring of a half orbit has dimension |X_D| = 2^{n−1} C(n, b). Stage 4 found it equal, in every computed
case, to C[x]/Ann(Σ_{ξ∈M(ν)} V^ξ), whose harmonics are Σ_{ξ∈M(ν)} H^ξ.
- **Proved here:** that sum has dimension exactly 2^{n−1} C(n, b), for every two-row ν.
- **What remains:** to prove levelness for two rows, one inclusion between H_{X_D} and Σ_M H^ξ is now enough. For example,
  f_ξ ∈ H_{X_D} for each ξ ∈ M(ν).

**Still open:**
- The twist beyond two rows. Stage 8 computed it on 338 graded pieces with n ≤ 8, including pieces with repeated labels. There the involution
  on labels has no analogue yet.
- Levelness itself.

## Update to the third note

docs/symmetry/note/lattice-shoji.tex/.pdf gains Proposition 4.4 (the duality, with (i)–(iii)) and its proof:
- the abstract and the introduction say the duality is proved for two rows;
- Section 5(c) points to the proposition;
- Question 7.2 now asks for the duality for every ν;
- Question 7.3 notes that, for two rows, levelness would follow from one inclusion.

The note is now 8 pages.
