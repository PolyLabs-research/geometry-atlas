# The note's independent review: report

2026-12-13.
- Predictions: docs/symmetry/review-predictions.md. Commit 9338e64, before any code. Amendment 1 is commit 1baaf0d, written
  before the rerun.
- Data:
  - data/symmetry/review_checks.json (rerun) and review_checks_firstrun.json;
  - review_closed_form.parquet (rerun) and review_closed_form_firstrun.parquet;
  - review_uniform_criterion.parquet.
- Script: scripts/review_checks.py, about 15 seconds.

## The review

An independent agent reviewed the draft note. It had only the note and the papers (Winter's thesis, Izmestiev, Ivrissimtzis and
Peyerimhoff, ILLP). It checked:
- every step of Lemmas 2.3, 3.1, 3.2 and 3.3;
- the proof of Theorem A and Corollary A';
- Lemma 5.1, Theorem B, Corollary 5.3, and Lemmas 6.1 and 6.2.

It found no error in the mathematics of the proofs. It reported:
- one false remark (4.1(b));
- one sign error (Section 6);
- one sentence that contradicts Theorem B;
- gaps in the wording of Corollary 5.3's proof and the case d = 1;
- several places that claim more than the numbers show;
- a list of minor points;
- one new observation.

The new observation:
- The uniqueness count of Lemma 3.3 never uses that p is an eigenvector. Applied to x0 itself, it gives Izmestiev's matrix of
  every Wythoffian polytope in closed form.
- I re-derived the observation before running anything.

## Result of the checks

| | Check | Cases | Result |
|---|---|---|---|
| RV1 | the review's counterexample to Remark 4.1(b): A3, end nodes ringed, x0 = omega_1 + 2 omega_3 | 1 | held |
| RV2 | closed form of Izmestiev's matrix against the polar (all facets), uniform and random ring values, dims 3-4 | 224 | held |
| RV3 | with c_i = beta_i/(m_i a_i), lambda_2 = 2 with multiplicity d and eigenspace = coordinates | 224 | first run FAILED (check bug), rerun held |
| RV4 | uniform shapes: S m proportional to 1 on R exactly when the one-orbit rule holds | 373 | held |

The numbers:
- RV1:
  - the edge entries are in the ratio 0.7000;
  - the edge lengths are 2 and 4;
  - 23% of the coordinate vector lies outside the lambda_2-eigenspace, so the polytope is not theta_2-spectral.
- RV2: the worst relative difference is 2.5e-13 over all entries, diagonal included. The worst balance residual is 1.4e-14.
- RV3:
  - first run: it failed in 8 of 224 cases, the tetrahedron and the 5-cell, all four settings each. The check kept
    min(d + 2, V - 1) eigenvalues in its dense branch, which for these simplices cuts off one copy of lambda_2. The residuals
    and lambda_2 itself were right.
  - amendment 1 kept every eigenvalue, and the rerun held: residual at most 3.0e-13, gap to the next eigenvalue at least 0.33.
    The simplices have no next eigenvalue, so the gap condition is vacuous for them.
  - Both runs are kept. This is the same slip as the first 5D-8D run (izmestiev-high amendment 1); I made it twice.
- RV4:
  - all 373 shapes agree;
  - where the one-orbit rule holds (92 shapes), the spread of S m is at most 8.9e-16;
  - where it fails, the spread is at least 0.25.

Read, not predicted:
- The uniform truncated tetrahedron's two edge entries are in the ratio 0.6.
- The uniform truncated cuboctahedron's are 0.8204 : 1 : 0.6133. The review's 1.218951 and 0.747547 are the same ratios,
  taken relative to the first kind.

## What it means

The review's observation is right, and it is stronger than the remark it corrects. It goes into the note as a proposition with
a proof (Lemma 3.3's computation at x0):
- **Closed form.** H(P) = kappa [(1 - sum beta_l/(2 a_l)) I + sum beta_i/(2 m_i a_i) A_i] for every Wythoffian P of an
  irreducible group.
- **Every Wythoffian polytope is a slowest drawing.** P is the slowest drawing of its own edge graph for the edge weights
  c_i = beta_i/(m_i a_i). Rays of positive weightings correspond one to one with rays in the open face. For all rings this is
  Ivrissimtzis and Peyerimhoff's bijection, now with an explicit inverse.
- **Winter's criterion is exact within this class.** A Wythoffian polytope of an irreducible group is theta_2-spectral exactly
  when its Izmestiev matrix is constant on edges. So within this class, Theorem 3.14 of Winter's thesis does characterize
  theta_2-spectral polytopes. The open question 3.19 is about everything else.
- **Uniform shapes.** The condition is S m proportional to 1 on R. In all 373 catalogue shapes this happens exactly under the
  one-orbit rule, with a wide margin. The note no longer says "no proof of the converse": the criterion is proved, and its
  agreement with the diagram rule is a finite computation.

## The review's other points, and what changed in the note

| Point | Change |
|---|---|
| Remark 4.1(b) false for non-uniform ring values | rewritten with the new proposition; the diagram rule needs equal ring values |
| sign error: theta_2 I - A should be A - theta_2 I | fixed; independence now argued from the non-constant entries |
| "8 on the boundary" contradicts Theorem B | now "within 1e-12 of the wall (rounding)"; margins 5e-16 to 9e-13 |
| Corollary 5.3: "p* and Sym(r)p* span" garbled | rewritten: the Rodrigues form, positivity of Gamma by (M1), and the solution line |
| Corollary 5.3 uses two unstated facts | stated: W+ irreducible for d >= 3 (reflection character d - 2 != 0); G+ connected |
| d = 1 | d >= 2 throughout (d = 1 is trivial) |
| Proposition C overclaims | renamed Observation C (numerical); "answers" became "indicates"; certificate limits stated (non-edges have no margin) |
| (b)-(d) "generic orbit" | the seeds are stated (random unit vectors in beyond_data.py, where the edge graph is G+) |
| (E), (H) "verified" | now "spot-checked" with counts; Whitney's theorem in d = 3; ILLP section 4.3 cited for A3+ |
| d = 4 lambda_2 "nevertheless equivariant" | restricted to c = 1 and most weightings; bottleneck weightings named |
| "combinatorially equivalent"/"convex copy" in d = 4 | now "same edge graph"; the face lattice was not compared (open_data's convex_copy compares edges only) |
| scope of Corollary A' | "Wythoffian polytopes of irreducible reflection groups", with the duoprism example |
| abstract wording | "same ringed set"; "Cayley graph of W+"; "Theorem A and its lemmas were checked on the 373" |
| open question 4 claimed an unproved argument | rewritten as a question with the data |
| minor points | Winter's sign convention noted (his Thm 3.13 states the signs of -H; the square gives H = adjacency of the 4-cycle); Lemma 6.1 proved in one line; "fundamental chamber"; Lemma 2.3's last step; Remark 4.1(a) exact (edge lengths proportional to sqrt2 : sqrt3 : 1); Schur's lemma named; prism remark made precise; barycenter automatic in Lemma 6.2; IP's Kassabov-type calculation named |

## Fact and assumption

- Facts computed here: the table above.
- Proved in the note: the closed form and its consequences, from Lemma 3.3. RV2 and RV3 check them; they do not prove them.
- Read in the sources today:
  - Winter's thesis, Theorem 3.13, states M_ij < 0 on edges and a unique negative eigenvalue. That is the convention of -H.
    For the square, Q°(t) is the rectangle [-t3, t1] x [-t4, t2], so the Hessian is the 4-cycle's adjacency matrix, with
    positive entries.
  - ILLP section 4.3: for the rotation group of the tetrahedron, the hulls of generic orbits (a > b > |c| >= 0) have the
    icosahedron's edge graph.
  - IP, Proposition 1.9, comes from "a slight modification of a calculation given in Kassabov".
- Not done: an exact certificate for Observation C. That is the next step.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/review_checks.py   # about 15 seconds
