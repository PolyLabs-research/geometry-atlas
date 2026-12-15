# Type D, stage 19: one level for every copy. Report

2026-12-15. Michael: "great work, can we explain the remained for the other shapes?" Predictions:
docs/symmetry/typeD-19-predictions.md (commit 95fd1b4). The look and its failed rules were recorded there before any n ≥ 8
computation.

**Records:**
- scripts/typeD_stage19.py, with data/symmetry/typeD19.json and typeD19_run.log (55.8 s);
- the look: scripts/typeD_stage19_look.py, with data/symmetry/typeD19_look.json and typeD19_look_run.log (n ≤ 7 only).

## Result: all held

| | Check | Prediction | Result |
|---|---|---|---|
| L1 | the rule reproduces every exotic row, every ν with 8 ≤ n ≤ 10 | every case | **held**: 694,421 of 694,421 entries; 966 of 966 orbits; 94 of 94 ν |
| L2 | the level is consistent: N_j(T) ≥ ν_j − d exactly when L(T) ≥ ξ^{(j,d)} | every copy | **held**: 12,222,737 of 12,222,737 |
| L3 | ungraded, one-part orbits: the count is the number of bitableaux with at least ν_j − d letters j outside (3 ≤ n ≤ 10) | every case | **held**: 758 of 758 orbits |

L1 by where the orbit's vector sits, n = 8 to 10:

| Vector | Orbits right |
|---|---|
| none (the bottom) | 94 of 94 |
| first block | 406 of 406 |
| one later block | 185 of 185 |
| several blocks | 281 of 281 |

The look's range (n ≤ 7) was re-run with the same script: 22,003 of 22,003 entries, 241 of 241 orbits. It is not a test.

Together, every one of the 1,207 orbits with 3 ≤ n ≤ 10 is reproduced, in every label and every degree. Since every bipartition
(λ; μ) is the orbit λ of the Jordan type λ + μ, that is the whole of Shoji's table of K̃_{χ,(λ;μ)}(t) for 3 ≤ n ≤ 10.

## The rule, in words

- **A copy is a pair of tableaux.** Every copy of a label χ^{(α;β)} in the bottom is a bitableau: an outside tableau of shape α and a
  sign tableau of shape β. Together they use the letter i exactly ν_i times, one for each box of row i of ν. Its degree is
  |β| + 2(n(ν) − charge). This is Liu–Shoji's model of the bottom.
- **Each orbit is a vector.** The orbit ξ is a vector v of the Jordan type ν, a sum of parts x^d e_j: one in block j, at depth d.
- **A part in the first block.** The copy survives v = x^d e_1 exactly when at least ν_1 − d of the letters 1 sit in the outside
  tableau.
- **A part in a later block j.** First move block j's letters to the front of the alphabet. The Lascoux–Schützenberger reflections
  do this, keeping the shape and the degree. Then ask the same question: are at least ν_j − d of the new 1s outside?
- **Several parts.** The copy survives v exactly when it survives every part. Its level, the largest orbit it survives, is the join
  over the blocks.

## What it explains: the remainder

Stage 17's route count failed in 179,348 cases with n ≤ 10 (a case is an orbit and a label of the bottom in one degree). The rule
reproduces every one of them. Recomputed here, the failures sit as follows:

| Kind of ν | Vector of the orbit | Cases | Failures of min(m, R) | Copies short |
|---|---|---|---|---|
| hooks | first block | 159,879 | 25,045 (15.7%) | 164,328 |
| hooks | one later block | 44,408 | 12,176 (27.4%) | 96,660 |
| hooks | several blocks | 46,270 | 10,489 (22.7%) | 46,405 |
| distinct long columns | first block | 189,143 | 45,738 (24.2%) | 236,348 |
| distinct long columns | one later block | 142,613 | 37,790 (26.5%) | 189,759 |
| distinct long columns | several blocks | 97,610 | 20,190 (20.7%) | 61,748 |
| repeated long columns | first block | 97,873 | 13,934 (14.2%) | 35,227 |
| repeated long columns | one later block | 52,423 | 7,671 (14.6%) | 15,955 |
| repeated long columns | several blocks | 51,163 | 6,315 (12.3%) | 12,546 |

- **No failures at the bottom.** All 164,572 bottom cases agree.
- **Agreement by kind matches stage 17:** 85.1% for hooks, 79.1% for distinct long columns and 87.9% for repeated long columns.
- **Where the failures are:**
  - **The vector in the first block: 84,717 failures (47.2%).** Here the D-type columns are the shortest ones.
    - The routes ask only that each D-type column have some outside coordinate, with any letter on it.
    - The rule asks for as many 1s outside as there are D-type columns. Each column of ν has exactly one 1, its top box.
  - **The vector in one later block: 57,637 failures (32.1%).** The same test applies after the reflections. They move letters
    between columns, so a copy can have the right letter outside and still fail, or the other way round.
  - **The vector in several blocks: 36,994 failures (20.6%).** The copy must pass the test once for each part.

**The two smallest failures, read by the rule.**
- **ν = (2,1,1,1), top orbit.** The vector generates the first Jordan block, so the outside tableau must hold both 1s.
  - χ^{((2,1,1);(1))} in degree 9 has two copies, and the routes counted both.
    - Only the copy with outside rows (1,1), (2), (4) and sign box 3 survives.
    - The copy with sign box 1 stops at level (1,1,1,1).
  - χ^{((1,1,1);(1,1))} in degree 10 has one copy. Its sign tableau holds a 1, so the top keeps none.
- **ν = (2,2,1), orbit ((1,1,1);(1,1)).** The vector sits in block 3, the row of length 1.
  - χ^{((2,1);(1,1))} in degree 8 has two copies:
    - outside (1,2)/(3), sign (1)/(2), with N₃ = 0 and level (1,1,0);
    - outside (1,2)/(2), sign (1)/(3), with N₃ = 1 and level (1,1,1).
  - Only the second survives. Yet it is the first that has its letter 3 outside. The reflections make the difference.

## Reads (not registered)

- **R2: later blocks matter often.** Of the 2,823,386 copies with 3 ≤ n ≤ 10, 479,571 (17.0%) have a level bigger than their 1s alone
  give, so a later block decides it.
- **Levels per ν.** The most distinct levels in one ν is 24, for (7,2,1).

## What it means

**An explicit count for every orbit.**
- Stages 15 and 16 found and proved one for (a, 1, 1).
- Stage 17's route count was the natural general guess, and it failed in 12–21% of cases beyond the proved families.
- The rule here reproduces every case with n ≤ 10, including all 179,348 failures.

**A conjectured charge formula for every double Kostka polynomial.**

K̃_{(α;β),(λ;μ)}(t) = Σ t^{|β| + 2(n(λ+μ) − charge(T))}, over the bitableaux T of shape (α; β) and content λ + μ with L(T) ≥ λ.

- It extends Liu–Shoji's Theorem 3.12 from the bottom orbit (λ = ∅) to every orbit.
- It contains Achar–Henderson's Corollary 5.3: with no sign part, the count does not depend on the orbit.
- Neither paper read for this stage has a formula like it. A broad search found none either. That is not proof that none exists.

**Status.**
- **Computed:** the whole rule, for every bipartition with 3 ≤ n ≤ 10. It was found on n ≤ 7 and held out of sample on n = 8 to 10.
- **Derived (resting on cited results):** the ungraded count for one-part orbits. It follows from Achar–Henderson's Proposition 5.8
  by torus localisation: the fixed subspaces are the coordinate ones with enough letters j outside. L3 checks that derivation.
- **Not proved:**
  - the degrees for later blocks: the reflections were found, not derived;
  - the several-part case: it uses the lattice law, which is itself proved only for two rows and (a, 1, 1).

**How it relates to stage 18.**
- The route count is blind to which letter sits on which coordinate. The rule is not, and that difference is the remainder.
- Stage 18 found the losses as linear relations among products of column harmonics. The rule's letter tests are their combinatorial
  trace. How exactly the reflections arise from those relations is open.

**Next, by value.**
1. **Prove the first-block case.** It is the simplest: "enough 1s outside", no reflections. It already covers 47% of the remainder.
   Achar–Henderson's subspace formula, with the first block split off as a direct summand at the top, is the natural start.
2. **The swap twist in terms of bitableaux.** Stage 14's twist exchanges D and B columns. The rule should turn it into an operation
   on bitableaux, and finding it would test the rule from a new side.
3. **Write it up:** a section of the third note, and the website.
