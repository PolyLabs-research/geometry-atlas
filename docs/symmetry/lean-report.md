# Lean as a second check of the note's proofs: report

2026-12-14. Michael asked "Can we use lean as a separate verification for proofs?", then said "Yes, go" to a pilot.
- Predictions and the 13 statements: docs/symmetry/lean-predictions.md and lean/AtlasProofs/*.lean, commit 311141d, before any proof.
- Proofs: lean/AtlasProofs/ (Lean 4 v4.35.0, mathlib v4.35.0).
- Every check: lean/check.sh, about 80 seconds once mathlib's prebuilt cache is in place.
- Amendment 1 (commit 0a3beca, before its code): Michael's rule, no `sorry` in any Lean file. The control N1 is retired and replaced
  by T1, T2 and an axiom scan of the export (scripts/lean_export_tamper.py).
- Log of the final run: data/symmetry/lean_check.log.

## Result: all five predictions and the controls held

| | Check | Result |
|---|---|---|
| L1 | all 13 statements proved, no `sorry` | held |
| L2 | statements unchanged since 311141d | held: the 13 statements and the 9 definitions they use are textually identical |
| L3 | axioms | held: `propext`, `Classical.choice` and `Quot.sound` for 12 theorems; `flip_symmetry` needs only `propext` |
| L4 | three independent checks | held: (a) leanchecker replayed all six modules; (b) nanoda checked 32,213 declarations with no errors; (c) the Lean kernel accepted the same export from scratch |
| L5 | no gap in the note | held: no error and no missing hypothesis; two divisions are now justified in the note's text (below) |
| N1 | control: a false statement proved by `sorry` is flagged | held: `#print axioms` lists `sorryAx`, and nanoda refuses the export. Retired by amendment 1 (no `sorry` anywhere) |
| L4(d) | amendment 1: axiom names in the export | held: exactly `propext`, `Classical.choice`, `Quot.sound` |
| T1 | amendment 1 control: `factor_two` given `T_products`' proof | held: rejected by both checkers |
| T2 | amendment 1 control: `factor_two` proved by a stray axiom | held: nanoda rejects it, the axiom scan flags it, `leanchecker --from-export` accepts it (no axiom list), all as predicted |

Details:
- **L2, a stronger look** (not registered): a separate build of commit 311141d and the final build print the 13 fully elaborated
  statements (`pp.all`) byte for byte identically, 75,826 bytes each.
- **L4(b)**: the export holds the 13 theorems and everything they depend on, down to the axioms. That is 219 MB and 32,213
  declarations, of mathlib and Lean's core library as well as ours. nanoda is a type checker written separately, in Rust. It
  permitted only the three standard axioms and needed 14 seconds and 0.3 GB. It also prints back each statement it checked;
  those printouts are in the log.

## Amendment 1: no `sorry` anywhere

Michael's rule, after the pilot closed: "lets never use 'sorry' in lean proofs". Two things had used it: the 13 placeholders
of the registration commit (311141d, kept in history), and the control N1. N1 held, but its file is removed. No Lean file in
the repository now contains `sorry` or a stand-in axiom, and check.sh fails if one appears. From now on, statements are
registered as Prop definitions (`def Statement : Prop := ...`) and proved later as `theorem name : Statement`.

The new controls tamper with copies of the export of the real proofs:
- **T1 (wrong proof).** `factor_two` is given the proof of `T_products`, a valid proof of a different statement.
  - The Lean kernel rejects it with "declaration type mismatch" and prints both statements.
  - nanoda rejects it too, but by stopping on an internal assertion (`assertion failed: self.def_eq(u, v)`), not with an
    error message.
- **T2 (stray axiom).** A new axiom states exactly `factor_two`'s statement and serves as its proof.
  - nanoda refuses the export ("unpermitted axiom AtlasProofs.tamperedAxiom").
  - The axiom scan flags it.
  - `leanchecker --from-export` accepts it, as predicted: it checks that proofs are well typed, not which axioms they use.
- **L4(d).** The axiom scan of the real export finds exactly `propext`, `Classical.choice` and `Quot.sound`.

## What is now machine-checked

- **Proposition 5.2(ii), the tangent cone.**
  - The change of coordinates (`cone_coordinates`): with x = sum z_k n_k and u = -z, x lies in K_p exactly when u >= 0 and
    (C u)_m <= (a_m/2) sum u_k/a_k.
  - The vertices of the section P_p (`two_le_card_supp`, `extreme_point_support`). No point of P_p has fewer than two nonzero
    coordinates, and every vertex has exactly two, i and j, with (C u)_i = a_i or (C u)_j = a_j.
  - The proof moves a supposed vertex with three nonzero coordinates along a direction that keeps the sum and the one possible
    tight row, as the note says.
  - The control `control_sign_needed` shows that the sign condition C_ij <= 0 cannot be dropped: with off-diagonal entries 1/4,
    (2/3, 2/3, 2/3) is a vertex with three nonzero coordinates.
  - `example_A3` shows the hypotheses can be met and a vertex exists.
- **Proposition 5.2(i), the key inequality.** The telescoping p - w p = sum_t 2 a_(i_t) beta_t holds along any word
  (`sub_act_eq`). If every beta_t is a positive root, then <p - w p, v> >= 2, with equality exactly for words of length one
  (`key_inequality`).
- **Lemma 3.3 and the bracket of Proposition 4.1** (`row_eq_zero_iff`): the row of x_0 vanishes exactly on the line
  c'_i = kappa beta_i/(2 m_i a_i), c_0 = kappa (1 - sum beta_l/(2 a_l)).
- **Proposition 4.1(i)** (`equal_edge_entries_iff`): the edge entries are all equal exactly when a is an eigenvector of S diag(m).
- **Proposition 6.3's consequences and Corollary 6.5.**
  - T_ij is proportional to xi_i xi_j (`T_eq`).
  - For d = 4, T_12 T_34 = T_13 T_24 = T_14 T_23 (`T_products`).
  - The flip preserves the diagrams of A_4 and F_4 but not that of B_4 (`flip_symmetry`).
  - With a and b flip-invariant, w_13 = w_24 = 2 w_12 = 2 w_34, where nu is read off the Coxeter matrices (`factor_two`).

## L5: two divisions the note did not justify

The formal statements carry as hypotheses every fact they divide by. Two of these the note used without saying why they hold:
- **m_i >= 1.** Lemma 3.3 divides by 2 m_i a_i, but said only "As a_i != 0". Here m_i = |N_i| >= 1, because s_i x_0 is in N_i.
  Proposition 4.1(i) uses the same fact.
- **b_k > 0.** Proposition 6.3 divides by b_k = <p, omega_k>. It is positive because p = sum_l a_l omega_l with a_l > 0, and
  Gamma = C^(-1) is entrywise positive.

Both follow at once from the definitions. They are facts of the setting, like a_k > 0, not missing hypotheses, so no statement
changes. The note now says both, on pages 5 and 10. The note's section on computational evidence also gains a paragraph on the Lean check.

## What the Lean proofs take as given

These inputs are listed per statement in the predictions file. They are still checked by hand, by citation, or numerically:
- that the beta_t of a reduced word are positive roots (Humphreys, Sections 1.6-1.7);
- the reduction to the row of x_0, and the orbit-sum identity from the proof of Lemma 3.2;
- Proposition 6.3's formula for T_ij itself (polar faces, volumes, Jacobi's identity);
- that the flip fixes p (Corollary 6.5's simple-eigenvalue argument);
- that the extreme rays of K_p go through the vertices of its section (standard convexity).

Not in the pilot:
- Theorem A's spectral argument (Perron-Frobenius, Izmestiev's theorem);
- the exact certificates of Propositions C and E;
- Theorem D (classification).

## Read, not predicted

- **Effort.** The proofs took about 15 minutes after the registration commit, 769 lines in all. The most work went into the vertex
  theorem of Proposition 5.2(ii): a limit argument for the size of the step, a three-coordinate kernel vector from a 3x3 determinant,
  and the pigeonhole step. Next came the indexing in the telescoping identity.
- **Running time.** leanchecker took 17 seconds but up to about 20 GB resident, as it loads mathlib once per module. nanoda took
  14 seconds and 0.3 GB. The kernel check from the export took 35 seconds.
- **The kernel replays do not catch `sorry`.** `leanchecker --from-export` also accepted N1's export, because it has no list of
  permitted axioms. The replays show that the proofs are well typed. It is the axiom checks (L3, nanoda's list of permitted
  axioms and, since amendment 1, the scan of the export) that rule out `sorry` and stray axioms. check.sh runs them all.
- **lean4lean**, also bundled, could not read this toolchain's .olean files ("incompatible header").
- **One linter warning.** `two_le_card_supp` carries an unused `[DecidableEq ι]` from the section variables. It is part of the
  registered statement and harmless, so it stays.

## Fact and assumption

- **Machine-checked:** the 13 statements exactly as written in lean/AtlasProofs, from the three standard axioms, by two
  independent kernels.
- **By reading (mine):** that each Lean statement says what the note claims. The table in the predictions file pairs them, and
  nanoda's printout in the log shows each statement as checked, for comparison with the note.
- **Assumed:** the inputs in the section above.

## Next, if wanted

- Positive roots of finite reflection groups (mathlib has Coxeter systems but not yet this): it would remove the key inequality's
  main hypothesis.
- Jacobi's identity for complementary minors (a Schur-complement determinant), the last step of Proposition 6.3.
- The orbit-sum identity of Lemma 3.2 (an average over a finite group).

## Reproduce

    lean/check.sh   # needs elan; `lake exe cache get` in lean/ first; about 80 seconds, up to ~20 GB memory
