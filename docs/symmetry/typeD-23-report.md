# Type D, stage 23: two long columns, the first block, and the top orbit of every shape. Report

2026-12-15. Michael: "two columns sounds tough, think you've got it in you to carry on". Predictions:
docs/symmetry/typeD-23-predictions.md (commit c08edcc; proofs on paper and checks registered before any run past the look).

**Records:**
- scripts/typeD_stage23.py, with data/symmetry/typeD23.json.
- Run logs, two throttled units run side by side, each on one core under the thermal guard:
  - typeD23_a_run.log: S1 to S6, S8, S9, S11, 23 s;
  - typeD23_b_run.log: S10 and S7, 309 s.
- The reads (`typeD_stage23.py reads`, 5 s) were run by hand before the units; their output is the `reads` section of
  typeD23.json.

**Before the run.**
- A smoke test on small cases, below or outside the registered ranges, checked the script's helpers against the look scripts.
- It found one coding slip. The script built the orbit d = 0 as "bottom minus the lower strata", which needs the high strata. The fix
  computes d = 0 from Theorem 6 directly, as the predictions state.
- No prediction was changed.

## Result: all held

| | Check | Prediction | Result |
|---|---|---|---|
| S1 | Lemma 1: cyclage on every word of partition content of length 8; the prefix of 1s on every u with \|u\| = 7, three values of m each | every case | **held**: 73,907 of 73,907; 34,443 of 34,443 |
| S2 | Lemma 2 (a) = (b) on s_γ, \|γ\| ≤ 7, m ≤ 4; Corollary 7, 𝔍_m H̃_θ = H̃_{(m,θ)}, \|θ\| = 8 and 9 | every case | **held**: 225 of 225; 156 of 156 |
| S3 | Lemma 3, 11 ≤ \|λ\| ≤ 14, every M | every case | **held**: 2,379 of 2,379 |
| S4 | Lemma 4: the rule with S = Y_γ, \|γ\| = 10 and 11, m ≤ 6; independence of S, \|γ\| = 7, entries ≤ 4, m ≤ 4 | every case | **held**: 8,631 of 8,631; 55,760 of 55,760 (470 keys) |
| S5 | Proposition 5, every tableau P with a content of size 7 on letters ≥ 1 (37 contents), 0 ≤ m ≤ 4 | every class | **held**: 34,044 of 34,044 classes |
| S6 | Theorem 6's middle step, every ν̂ ⊢ 6 and ⊢ 7, every m, every T″ | every case | **held**: 36,353 of 36,353 |
| S7 | Theorem 6, identity (E), every ν ⊢ 13 with two long columns | every case | **held**: 30 of 30 shapes, 30,194,607 top copies |
| S8 | Lemma 8 over 𝔽_2, 𝔽_3 (\|U\| = 5, m ≤ 7) and 𝔽_5 (\|U\| ≤ 3, m ≤ 5) | every case | **held**: 205 of 205 |
| S9 | Lemmas 9 and 10, module side, complete n = 11 exotic table | every stratum | **held**: 139 of 139; 56 of 56 |
| S10 | Lemmas 9 and 10, rule side, every bitableau with n = 9 and 10 | every stratum | **held**: 164 of 164; 72 of 72 |
| S11 | Theorem 11's closed formula against the exotic rows, every eligible ξ^{(1,d)}, n ≤ 11 | every orbit | **held**: 921 of 921 |

## What is proved

**Theorem (the top orbit of every shape).** Identity (E) holds for every ν. So the conjecture holds at the top orbit (ν; ∅) of every
shape, in every degree. In the third note this is Theorem 6.20. Like stages 20 and 22, it rests on Kato's theorem and on
Achar–Henderson. Stage 20 had reduced it to (E), a statement of type A, and checked that statement to n = 12; stage 23 proves it.

**Theorem (the first block).**
- For every ν, the conjecture holds in every degree at the first-block orbits ξ^{(1,d)} with d = 0 and with d ≥ ν_2 − 1.
- In particular it holds on the whole first block of every shape with ν_2 ≤ 2, which means the hooks and every shape with two long
  columns, ν = (m, 2^b, 1^c).
- This is Theorem 6.23 in the note.

How the proof goes:
1. **The top statistic (Lemma 1).**
   - Cyclage, charge(ux) = charge(xu) + 1 for x ≠ 1, has a three-line proof: the two words have the same standard subwords, and
     only x changes index.
   - With a prefix of 1s, charge(1^m u) = charge(û) + |u|.
   - Together: a top copy ((1^m R; L); T″) has cocharge cc((R w(T″) w(L))^) + |L|. In other words, T″ sits between the rest of the
     first row and the lower rows.
2. **The zeros' identity (Proposition 5).**
   - Add a letter 0. For every tableau P with m zeros, the pairs (L, R) with L·0^m·R = P carry Bernstein terms s_{(m+|R|, sh L)}.
     These add up to s_{sh P}, and only one of the pairs is a genuine tableau.
   - The identity has no charge in it.
   - Its proof combines three things. The crystal operators fix the letter 0, so the shape of L·0^m·R depends only on the shapes.
     A computation with the Yamanouchi tableau gives the relocation rule (Lemma 4). The rule reduces the identity to Lemma 3, a sum
     of Bernstein terms over the horizontal strips that cover the first M columns.
3. **The top orbit (Proposition 6.18, Theorem 6.20).**
   - Fix T″ and group all pairs (R, L) by plactic class. By the zeros' identity, the genuine copies weigh the same as all pairs.
   - Then swap T″ and L by any Littlewood–Richardson bijection.
   - Group by S′ = R·L̃. This gives Jing's operator on Schur functions, 𝔍_m s_γ = Σ q^{|γ̃|} s_{(m+|γ/γ̃|, γ̃)}.
   - So the rule side is 𝔍^X_m H̃_ν̂[X + qY]. With T″ empty, the same argument proves Jing's theorem 𝔍_m H̃_θ = H̃_{(m,θ)}
     (Corollary 6.19). That identifies the module side, Theorem 6.5.
4. **The strata (Lemmas 6.21, 6.22).**
   - Split the first block by k = dim(W ∩ C), or by the number of 1s outside.
   - For 1 ≤ k ≤ ν_1 − ν_2, stratum k is h_k times stratum 0 of ν^{(k)} = (ν_1 − k, ν_2, …), on both sides:
     - on the modules, by Goursat and an average over extensions (Riedtmann's formula and Macdonald's Hall algebra);
     - on the bitableaux, because the 1s outside are dead.
   - Stratum 0 is the top with the tableaux exchanged and the degree raised by n.
   - Every orbit d ≥ ν_2 − 1 is the bottom minus strata of these two kinds.

## The remainder, after this stage

Of stage 17's 179,348 failures of min(m, R) with n ≤ 10 (reads, typeD23.json):

| Where | Failures | Status |
|---|---|---|
| Hooks, every orbit | 47,710 | proved (stages 20, 22) |
| Two long columns, the first block | 48,031 | **proved (this stage)** |
| Three or more long columns, ξ^{(1,d)} with d = 0 or d ≥ ν_2 − 1 | 7,214 | **proved (this stage)** |
| Two long columns, the later blocks and the joins | 53,571 | open |
| Three or more long columns, the later blocks and the joins | 18,395 | open |
| Three or more long columns, ξ^{(1,d)} with 1 ≤ d ≤ ν_2 − 2 | 4,427 | open |

So 102,955 of the 179,348 failures (57.4%) are now explained by theorem. The rule held on all of them up to n = 11 (stages 19 and 20).

*Correction, added after the report.* The report first gave one row, "three or more long columns, the rest, 22,822". The note and the
README then called all 76,393 open failures "later blocks and joins". That is wrong for shapes with three or more long columns, whose
first block is still open at 1 ≤ d ≤ ν_2 − 2. The independent review of the site update caught it. The split above is the
`reads_split3` section of typeD23.json (`typeD_stage23.py split3`, 1 s). Of the 76,393, 71,966 are at the later blocks and the joins
(28 first-block orbits carry the other 4,427).

## What it means

- **(E) was a theorem of type A all along.** It is a two-alphabet form of Jing's theorem: the copies with every 1 outside are
  counted by Jing's operator applied to the bottom of ν̂. The proof also gives a combinatorial proof of Jing's theorem in the
  normalisation of H̃.
- **The proof turns on a charge-free identity.** Charge enters only through two moves, cyclage and the prefix of 1s. The rest is
  the plactic monoid and Bernstein's straightening.
- **A failure along the way.** The first guess was that L is free of zeros exactly when the strip covers the first m columns. It
  failed on 21,573 of 303,382 pairs. The right bound is M, the largest column of λ/γ, and this is where the relocation rule came from.

**Next.** For two long columns, the later blocks and the joins (53,571 failures):
- the heads at block 2 (the 2s, when m > 2) and at block b + 2 (the 1s, when c > 0);
- they need the reflections σ_1 and σ_{b+1}, …, σ_1, with two standard subwords.

For three or more long columns, the first block is open only at 1 ≤ d ≤ ν_2 − 2, where single high strata are needed.
