# Type D, stage 22: the remainder for hooks, every orbit. Report

2026-12-15. Michael: "lets get started on the remainer". Predictions: docs/symmetry/typeD-22-predictions.md (commit a08ed19; proofs
on paper and the checks registered before any run past the look).

**Records:**
- scripts/typeD_stage22.py, with data/symmetry/typeD22.json and typeD22_run.log (194 s);
- the look: scripts/typeD_stage22_look.py, with data/symmetry/typeD22_look.json and typeD22_look_run.log.

## Result: all held

| | Check | Prediction | Result |
|---|---|---|---|
| H1 | Lemma 1's formula against the complete n = 11 table: every orbit (1, s) of every hook | every case | **held**: 54 of 54 |
| H2 | Lemma 2 (N_2 for hooks), every hook bitableau with n = 10, 11 | every copy | **held**: 4,496,562 of 4,496,562 |
| H3 | Lemma 4: F, F^{(1)}, F^{(2)} by enumeration, j + b ≤ 10 | every case | **held**: 55 of 55 for each of the three |
| H4 | Theorem 5's steps, every hook with n ≤ 11 and 1 ≤ k ≤ m − 1: Ψ_k = A_k + B_k = M_{k−1} − M_k | every case | **held**: 165 of 165, both equalities |
| H5 | Proposition 6's charge differences, every hook bitableau with n ≤ 11 | every copy | **held**: 4,651,122 of 4,651,122 |

The look had already checked Lemma 1 on 156 of 156 orbits with n ≤ 10, and Lemma 2 on 154,560 of 154,560 bitableaux with n ≤ 9.

## What is proved

**Theorem (every orbit of every hook).** For ν = (m, 1^r), the conjecture holds at every orbit, in every degree. Like stage 20, this
rests on Kato's theorem and on Achar–Henderson. In the third note it is Theorem 6.12, with Lemmas 6.9 to 6.11. Stage 20 settled the
first block: the top, and every orbit whose long column is of type B. The rest are the orbits (1, s), with vector
v_s = x^{m−1−s} e_1 + e_2:
- the later block, s = 0 (v ~ e_2), where the rule needs a reflection;
- the joins, 1 ≤ s ≤ m − 2.

The proof has four steps.
- **The module (Lemma 1).** Goursat's lemma, now with e_2 ∈ U, gives Frob H^{(1,s)} in closed form, a sum of Gaussian binomials times
  Hall–Littlewood products.
- **The reflection, made concrete (Lemma 2).** σ_1 sees m ones and a single 2. For 1 ≤ N_1 ≤ m − 1, N_2 = 1 exactly when the 2 sits in
  row 2 of the outside tableau or in row 1 of the sign tableau: left of T′'s last 1, or right of T″'s last 1.
- **The smallest single letter (Lemma 4).** In a tableau with j ones and b single letters, the comaj generating function is
  h_j H̃_{(1^b)}. The part with the smallest single letter in row 1 is H̃_{(j+1,1^{b−1})}; turn that letter into a 1 to see it.
- **The match.** Split the copies with N_2 = 1 by N_1 = k. The shuffle lemma's recursion, applied after the anchor, gives case A (the
  2 in row 2 of T′) and case B (the 2 in row 1 of T″). The Hall–Littlewood Pieri identity on both alphabets, with
  [r−1, a](q^a − 1) = [r−1, a−1](q^{r−a} − 1), makes Ψ_k equal to M_{k−1} − M_k, and summing over k telescopes to M_s.

**Proposition (the exchange for hooks).** Stage 21's W1 and W2 hold for every hook bitableau.
- **The level.** The exchange trades the two last 1s, so N_2(T*) = 1 − N_2(T), and the level formula gives L(T*) = ν − L(T).
- **The charge change.** It is a telescoping sum plus the anchors' term: r·N_2 − a, r − a or −a, according as 1 ≤ N_1 ≤ m − 1,
  N_1 = m or N_1 = 0. That equals |L(T)| − |α|.

**Corollary.** For every hook, stage 14's duality of the graded pieces holds.

*Clarification, added later (15 December 2026, on review of the site update).* Stage 14's duality is E4, the swap twist of the
Möbius sums g(ξ). The corollary proves it for every hook. For the graded pieces G_ξ themselves, E4 gives the duality only where the
lattice law holds. Among hooks, the law is proved only for r ≤ 2: two rows and (a, 1, 1).

## The remainder, after this stage

Of stage 17's 179,348 failures of min(m, R) with n ≤ 10:
- **Explained by theorem:** all 47,710 for hooks, by stage 20 together with this stage.
- **Left:** the shapes with two or more long columns, 131,638 failures: 103,718 with distinct long columns and 27,920 with repeated
  long columns.

The rule held on all of them up to n = 11 (stages 19 and 20).

## What it means

- **The first proofs of the reflections and the joins.**
  - For hooks the reflection is a statement about where a single letter sits relative to two particular 1s.
  - The join of two single-part orbits is the intersection of their copies.
  - Both come out of the same shuffle recursion that proved the first block.
- **The exchange has a mechanism.** For hooks it is a telescoping sum, and its anchor term is where the reflection enters.

**Next.** Two long columns are the natural next family, the smallest being ν = (2, 2, 1) and (3, 2, 1).
- With two long columns the charge has two standard subwords, so Lemma 2's "single 2" is replaced by a pair of letters with
  multiplicity.
- Goursat's lemma then needs U ⊆ V′ with x ≠ 0 on V′.
