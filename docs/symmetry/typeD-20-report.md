# Type D, stage 20: the first block, as far as it can be proved. Report

2026-12-15. Michael: "go on 1 2 3" (item 1). Predictions: docs/symmetry/typeD-20-predictions.md (commit d15dd75, registered before
any run).

**Records:**
- scripts/typeD_stage20.py, in three modes:
  - p1, logged in typeD20_p1_run.log;
  - p2, logged in typeD20_p2_run.log for n ≤ 11 and typeD20_p2b_run.log for n = 12;
  - p34, logged in typeD20_p34_run.log.
  All results are in data/symmetry/typeD20.json.
- The complete n = 11 exotic table: data/symmetry/exotic_rows_all11.json and exotic_rows_all11_run.log. It was made by
  scripts/exotic_rows_modp.jl in allrows mode, n ≤ 11. B11 has 752 characters, 192 evaluation points and no check failures, and all
  its polynomials are nonnegative. It took 4,132 s under the thermal guard.
- After registration: scripts/typeD_stage20_lemmas.py, with data/symmetry/typeD20_lemmas.json and typeD20_lemmas_run.log.

**How the runs went.**
- The machine ran hot throughout, with Tctl at 95–98 °C. Every unit ran pinned to one core under the thermal guard, which pauses at
  95 °C.
- P2 for n ≤ 11 ran while the n = 11 table was being computed.
- P2 at n = 12 took its Hall polynomials of size 11 from the n = 11 bottom rows already in exotic_rows_b11_sel.json. Those 56 rows
  are identical to the complete table's (56 of 56, checked after it finished).
- P1 and P3–P4 ran once the table existed.

## Result: all held

| | Check | Prediction | Result |
|---|---|---|---|
| P1 | Theorem D's formula equals the exotic row of the top orbit, every ν with 3 ≤ n ≤ 11 | every case | **held**: 187,432 of 187,432 entries, 191 of 191 ν |
| P2 | identity (E), every ν with 3 ≤ n ≤ 12 and every (α; β) | every case | **held**: 42,591 of 42,591 labels (31,155,702 bitableaux) |
| P3 | stage 19's whole rule on the complete n = 11 table | every case | **held**: 1,335,030 of 1,335,030 entries, 752 of 752 orbits |
| P4 | Theorem C at n = 11: every first-block orbit, ungraded | every case | **held**: 275 of 275 |

P2 by n:
- n ≤ 10: 9,571 of 9,571 labels. This follows from stage 19 and Theorem D, and was recomputed.
- n = 11: 10,681 of 10,681 labels (4,381,835 bitableaux), out of sample.
- n = 12: 22,339 of 22,339 labels (25,824,035 bitableaux), out of sample.

P3 by where the orbit's vector sits, all 752 orbits of B11:
- bottom: 56 of 56;
- first block: 275 of 275;
- one later block: 148 of 148;
- several blocks: 273 of 273.

Its consistency check, stage 19's L2, held for 58,199,574 of 58,199,574 copies, heads and depths. The new table's rows for n ≤ 10
equal exotic_rows_all10.json.

**With P3, stage 19's rule is now checked on every orbit with 3 ≤ n ≤ 11, 1,959 orbits in all, out of sample from n = 8.**

## What is proved

**As registered.** These were written on paper before any code. All of them rest on Kato's theorem and on Achar–Henderson's
Theorem 5.2 and Proposition 5.8.
- **Lemma A.** v = x^d e_1 lies in the first-block orbit ξ^{(1,d)}.
- **Lemma B.** x^d e_1 ∈ W exactly when dim(W ∩ C) ≥ ν_1 − d.
- **Theorem C.** Without degrees, the first-block rule holds for every ν. The same proof, a torus and Katz's theorem, works for every
  orbit whose vector lies in one Jordan block (the third note, Theorem 6.4).
- **Theorem D.** The top module is the bottom of ν̂ = (ν_2, ν_3, …), with a first row ν_1 added in the outside alphabet: Jing's
  vertex operator (Theorem 6.5).
- **Corollary E.** At the top orbit the rule is equivalent to identity (E), which involves only type-A objects (Corollary 6.6).

**Found during the stage, after registration: the first block of every hook.** For ν = (m, 1^r) and every 0 ≤ d ≤ m, the rule holds
at ξ^{(1,d)}, in every degree. This is the third note's Theorem 6.8, with Lemma 6.7. Its three ingredients:
- **The modules.** Split the W ∋ v by k = dim(W ∩ C).
  - For k < m, Goursat's lemma writes W as a subspace U ⊆ V′, where x = 0, together with a map φ into the socle of C/x^{m−k}C.
  - This gives the types (k, 1^u) or (k+1, 1^{u−1}) on W, and (m−k, 1^{r−u}) on V/W.
  - The Hall–Littlewood Pieri formula (Macdonald III.5) combines them into s^u h_k H̃_{(1^u)}.
- **The bitableaux.** Split them by the number k of ones outside. Every other letter is single, so the cocharge is the comaj of one
  shuffle of the outside word with the sign word.
- **A shuffle lemma.** Take a word on 1…a and a word on a+1…n.
  - Shuffles that start with the first word give [n−1, a−1]_q · q^{comaj x + comaj y}.
  - Shuffles that start with the second give q^a [n−1, a]_q · q^{comaj x + comaj y}.
  - The proof is an induction using the two q-Pascal identities.

Gessel's fundamental expansion of skew Schur functions (Stanley, EC2, Theorem 7.19.7) turns the outside tableau's weights, with its
1s removed, into h_k H̃_{(1^a)}.

The theorem covers the top orbit and every orbit whose long column is of type B. Those orbits hold 25,045 of stage 17's failures with
n ≤ 10, including the smallest, the top of (2,1,1,1).

**Checks run after registration.** These test the lemmas of the hook proof, which are proved; they are not registered predictions.
- **Both identities of the shuffle lemma:** every pair of words with n ≤ 8, 17,649 of 17,649.
- **The modified Pieri identity:** s^u h_k H̃_{(1^u)} = H̃_{(k,1^u)} + (s^u − 1) H̃_{(k+1,1^{u−1})}, for k, u ≥ 1 with k + u ≤ 11, 55 of 55.

## What it means

**The first block is settled for hooks and reduced for every ν.**
- Theorem C proves every count, ungraded, wherever the vector lies in one block.
- The graded statement is proved for the whole first block of every hook.
- For every ν the graded statement at the top orbit is reduced to identity (E), which held for n ≤ 12.

**What is left on the first block** is the graded case for other ν. There W ∋ x^d e_1 need not split, and Goursat's maps no longer land
in a line, so the strata are not a product of a Hall polynomial and a Pieri term.

**Beyond the first block**, the reflections and the joins remain unproved. P3 makes the evidence for them stronger: all 148 orbits
with the vector in one later block, and all 273 with several parts, held at n = 11.

## What remains open

- Identity (E) for every ν. It is a type-A statement: the bitableaux with every 1 outside are counted by Jing's vertex operator applied
  to the bottom of ν̂. It is proved here for hooks and checked for n ≤ 12.
- The graded first block beyond hooks, for 0 ≤ d < ν_1.
- The reflections, which are needed for a vector in a later block, and the joins, which are needed for a vector with several parts.
