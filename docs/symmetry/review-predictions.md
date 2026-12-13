# The note's independent review: checks of its claims, predictions before any code

2026-12-13. The draft note (docs/symmetry/note/wythoff-theta2.tex) was reviewed by an independent agent that had only the note
and the papers. It found no error in the proofs of Theorems A and B or in the lemmas. It reported:
- one false remark;
- a sign error;
- a sentence contradicting Theorem B;
- places that claim more than the numbers show;
- one new observation.

Michael: "Back to the research", read as continuing with the note. I check the points about proofs by reading. The
computational claims are checked here, and these predictions are written before scripts/review_checks.py exists.

## The new observation

The proof of Lemma 3.3 uses only a_i = <p, n_i> != 0, not that p is an eigenvector. I re-derived this before writing this file.
Applied to p = x0, it covers every Wythoffian polytope P = conv(W x0) with ring values a_i = <x0, n_i> > 0. Let:
- beta = S^-1 a, so that x0 = sum_i beta_i pi(n_i);
- S be the Schur complement of the note's Lemma 3.2;
- m_i be the number of type-i edges at a corner;
- A_i be the adjacency matrix of the type-i edges.

Then

    H(P) = kappa [ (1 - sum_l beta_l / (2 a_l)) I + sum_i beta_i / (2 m_i a_i) A_i ],   kappa > 0.

The reason: H(P) is invariant, supported on the edges and the diagonal, and kills the coordinates, so it lies in the line found
by Lemma 3.3. Consequences:
1. H(P) has equal edge entries exactly when a is an eigenvector of S diag(m). For uniform P (a proportional to 1), that is
   exactly when S m is proportional to 1 on R.
2. P is the slowest drawing P*(c) for the weights c_i = beta_i / (m_i a_i), which are positive because S^-1 > 0 entrywise. So
   every point of the open face of the chamber is a weighted slowest drawing. This is the analogue, for every ringed set, of
   Ivrissimtzis and Peyerimhoff's bijection for all rings.

## Checks, with the expected result (each holds only if every case holds)

- RV1 (the review's counterexample to Remark 4.1(b) as worded): A3, ringed set = the two end nodes, x0 = omega_1 + 2 omega_3.
  - Izmestiev's edge entries, computed from the polar with all facets (scripts/beyond_data.izmestiev), take two values. Their
    ratio is 0.70 +- 0.01 (the review reports 0.06734 and 0.04714).
  - The plain Laplacian's lambda_2-eigenspace is not the coordinate space, so P is not theta_2-spectral.

  Expected: both hold, so the remark is false as worded. It needs the ring values to be equal on the orbit.
- RV2 (the closed form):
  - Cases: every catalogue shape of dimension 3 and 4 (56 shapes), at its uniform ring values and at 3 random ring values
    each (a_i uniform in [0.2, 2], seed fixed), 224 cases in all. The corners at other ring values are built from the same
    group labelling; the edges are the same by Coxeter's description.
  - Test: the Izmestiev matrix computed from the polar equals the closed form times a positive factor, with worst relative
    difference below 1e-9 over all entries.
  - Inputs: m_i is counted from the edges at x0, S from the Gram matrix.
- RV3 (weighted slowest drawing): for the same 224 cases, take c_i = beta_i / (m_i a_i). Then:
  - the weighted Laplacian's lambda_2 has multiplicity exactly d;
  - its eigenspace is the coordinate space of P (residual below 1e-9);
  - the gap to the next eigenvalue is above 1e-6 relative.
- RV4 (uniform criterion, all 373 catalogue shapes): S m is proportional to 1 on R (relative spread below 1e-9) exactly for
  the shapes where the one-orbit rule holds (data/symmetry/spectral_rule.parquet). In every other shape the spread is above
  1e-6. Here m_i is counted from the stored coordinates and S comes from the group's Gram matrix.

## Read, not predicted

- The edge-entry ratios of named uniform shapes. The review gives 0.6 for the truncated tetrahedron, and 1.218951 and 0.747547
  for the truncated cuboctahedron.
- The smallest spread of S m among the shapes where the one-orbit rule fails.

## Amendment 1 (written after the first run, before the rerun)

- What the first run gave: RV1, RV2 and RV4 held. RV3 FAILED in 8 of 224 cases: the tetrahedron and the 5-cell, all four
  settings each. In those cases the multiplicity came out as d - 1.
- The cause is the check, not the claim. For these simplices (d + 1 corners) the dense branch kept only the first
  min(d + 2, V - 1) = d eigenvalues, so one copy of lambda_2 = 2 was cut off. The same slip happened in the 5D-8D run's first
  attempt. Residuals (below 1e-15) and lambda_2 = 2 were right in all 8 cases.
- The rerun keeps every eigenvalue in the dense branch. As registered, the gap condition is vacuous for the simplices, which
  have no eigenvalue after lambda_2.
- Both runs are kept: data/symmetry/review_checks_firstrun.json and review_closed_form_firstrun.parquet.
