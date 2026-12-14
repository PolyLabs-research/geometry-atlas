# Lean as a second check of the note's proofs: predictions before the proofs

2026-12-14. Michael asked "Can we use lean as a separate verification for proofs?", then said "Yes, go" to a pilot that starts
with Proposition 5.2 and the factor-2 chain.

Lean 4 v4.35.0 and mathlib v4.35.0 are in lean/ (lakefile.toml, lean-toolchain). This commit fixes 13 formal statements in
lean/AtlasProofs/*.lean. Each proof is `sorry` for now. No proof has been written yet.

## What each statement covers

| Lean theorem (file) | Claim in the note | Taken as given, not formalized |
|---|---|---|
| `cone_coordinates` (ConeVertices) | Prop. 5.2(ii): in the coordinates x = sum z_k n_k, u = -z, the cone K_p is {u >= 0 : (C u)_m <= (a_m/2) sum u_k/a_k} | the setting: ω dual to n, <n_k, v> = 1/a_k, s_m y = y - 2<y, n_m> n_m |
| `two_le_card_supp` (ConeVertices) | Prop. 5.2(ii): a point of the section P_p never has fewer than two nonzero coordinates | — |
| `extreme_point_support` (ConeVertices) | Prop. 5.2(ii): every vertex of P_p has support {i, j}, with (C u)_i = a_i or (C u)_j = a_j | that the extreme rays of K_p are the rays through the vertices of its section (standard convexity), and that these vertices are the directions p - r_ij^(+-1) p (the note computes this) |
| `control_sign_needed` (ConeVertices) | control: without C_ij <= 0 the claim fails (a vertex with three nonzero coordinates) | — |
| `example_A3` (ConeVertices) | control: the hypotheses can be met, and a vertex exists (A_3, a = 1) | — |
| `sub_act_eq` (KeyInequality) | Prop. 5.2(i): p - w p = sum_t 2 a_(i_t) beta_t along any word | — |
| `key_inequality` (KeyInequality) | Prop. 5.2(i): <p - w p, v> >= 2, with equality exactly for words of length one | for a reduced word, every beta_t is a positive root (Humphreys, Sections 1.6-1.7); every w other than 1 has a reduced word, of length 1 exactly for the simple reflections |
| `row_eq_zero_iff` (Uniqueness) | Lemma 3.3 (dim A_0 = 1) and the bracket of Prop. 4.1: the row vanishes exactly on one line | the reduction to the row of x_0; the identity sum over N_i of phi(q) = m_i p - 2 m_i a_i pi(n_i) (proof of Lemma 3.2); that the pi(n_i) are linearly independent |
| `equal_edge_entries_iff` (Uniqueness) | Prop. 4.1(i): equal edge entries exactly when a is an eigenvector of S diag(m) | S invertible and beta > 0 (the note gets both from the M-matrix property) |
| `T_eq` (ProductForm) | Prop. 6.3, "in particular": T_ij is proportional to xi_i xi_j | the product formula for T_ij itself (polar faces, volumes, Jacobi's identity) |
| `T_products` (ProductForm) | Prop. 6.3 for d = 4: T_12 T_34 = T_13 T_24 = T_14 T_23 | the same |
| `flip_symmetry` (ProductForm) | Cor. 6.5 and the remark after it: the flip i -> 5 - i preserves the diagrams of A_4 and F_4, not that of B_4 | — |
| `factor_two` (ProductForm) | Cor. 6.5: w_13 = w_24 = 2 w_12 = 2 w_34, with w_ij = T_ij / nu_ij | that the flip fixes p, so a and b are flip-invariant (the note's simple-eigenvalue argument) |

Not in the pilot: the spectral argument of Theorem A (Perron-Frobenius, Izmestiev's theorem), the exact certificates of
Propositions C and E (computer algebra), Theorem D (classification), and the polar-face and volume steps of Proposition 6.3.

## Predictions

- **L1 (proofs).** All 13 statements are proved, with no `sorry` left.
- **L2 (statements unchanged).** At the closing commit the 13 statements are identical to those in this commit; only the
  `sorry` proofs are replaced. A script compares the text of every declaration up to `:= by`. If a statement has to change,
  the change is registered here as an amendment first, and L2 fails.
- **L3 (axioms).** `#print axioms` (lean/Axioms.lean) lists at most `propext`, `Classical.choice` and `Quot.sound` for each of the 13.
- **L4 (independent checkers).** Three checks accept the proofs:
  - (a) `leanchecker AtlasProofs`, which replays every declaration of the project's modules through the Lean kernel;
  - (b) nanoda (`nanoda_bin`, a separate type checker written in Rust), on the export (`leanexport`) of the 13 theorems
    and everything they depend on, from the axioms up, with only the three axioms above permitted;
  - (c) `leanchecker --from-export` on the same export.
- **L5 (no gap in the note).** The note's arguments go through as written: no hypothesis beyond those in the table above is
  needed. If one is, L5 fails, and the note is corrected.

## Control of the checking pipeline

- **N1.** A scratch file outside the library, with one statement proved by `sorry`. `#print axioms` must show `sorryAx`, and
  nanoda must reject its export. If either passes it, the checks above mean nothing.

## Read, not predicted

- How long the proofs take to write, and which ones needed the most work.
- The size of the exported dependency closure, and nanoda's running time.
- `lean4lean` is also bundled with the toolchain. On a first try it could not read this toolchain's .olean files
  ("incompatible header"), so it is not one of the checks.

## Amendment 1 (2026-12-14, after the pilot closed): no `sorry` anywhere

Michael's rule: "lets never use 'sorry' in lean proofs". Two things in this pilot used it: the placeholders in the
registration commit (311141d, which stays in history) and the control N1 (lean/controls/N1.lean). N1 ran and held
(see the report). Its file is now removed, and no Lean file in the repository contains `sorry` or a stand-in `axiom`.

Future registrations write each statement as a Prop definition, with no proof: `def Statement : Prop := ...`. The proof
comes later, as `theorem name : Statement := by ...`. The statement is then type-checked when registered, and no
placeholder is needed.

N1 is replaced by two controls that tamper with the export of the real proofs. No hole goes into any Lean file.
- **T1 (wrong proof).** In a copy of the export, the proof of `factor_two` is replaced by the proof of `T_products`: a
  valid proof of a different statement.
  - Prediction: nanoda rejects it, and `leanchecker --from-export` rejects it.
- **T2 (stray axiom).** In a copy of the export, a new axiom `AtlasProofs.tamperedAxiom` states exactly `factor_two`'s
  statement, and `factor_two`'s proof becomes that axiom.
  - Prediction: nanoda rejects it as an unpermitted axiom.
  - Prediction: `leanchecker --from-export` accepts it, since it has no list of permitted axioms (as N1 showed).
  - Prediction: a new scan of the axiom names in the export flags it.
- **L4(d) (new).** The same axiom scan, on the real export, finds exactly `propext`, `Classical.choice` and `Quot.sound`.

check.sh runs T1, T2 and L4(d) and fails if any of them comes out other than predicted.
