# data/symmetry: shared numbers and symmetry

Made by scripts/sharing_data.py. Predictions: docs/symmetry/sharing-predictions.md. Report: docs/symmetry/sharing-report.md.

- sharing_shapes.parquet: per shape (dimension 3 to 8, measured by at least 2 stops in the tables that measured both regular and
  non-regular shapes): dimension, regular flag, corners, symmetries fixing a corner, stops, stop pairs, share of pairs sharing a value
  (within), size-matched baseline, lift.
- sharing_checks.json: C1 and C2 (both failed); read: the tables used, the non-whole-only version, the raw comparison over every table,
  and which stop pairs share values.

## Which shapes make three fields agree (scripts/spectral_data.py, scripts/spectral_amendment.py)

Predictions and amendment: docs/symmetry/spectral-predictions.md. Report: docs/symmetry/spectral-report.md.
- spectral_shapes.parquet: per shape (373, dimension 3 to 8): corners, edges, degree, regular, single ring, lambda_2 (control), the coordinates'
  eigenvalue and residual, breathing quotient and residual (elasticity), smallest nonzero frequency of the spring network (mechanics, where computed).
- spectral_checks.json: D1-D3 (D1 and D3 failed, kept; D2 held). spectral_amendment.json: A1 (one-orbit rule) and A2 (mechanics on large simple shapes),
  both held. spectral_rule.parquet: the one-orbit rule per shape.

## Why simple shapes vibrate at lambda_2 (scripts/vibrations_data.py; docs/symmetry/vibrations-predictions.md; vibrations-report.md)

- vibrations_shapes.parquet: per shape (373): number of rings, dimension of the symmetric movement fields, residual of K - L x I on them,
  their eigenvalues and those eigenvalues' multiplicities in L, lambda_2; for simple shapes the corner floor gamma_min and the slowest vibration mu.
- vibrations_checks.json: V1-V3, all held.

## The slowest vibration outside the catalogue (scripts/beyond_data.py; docs/symmetry/beyond-predictions.md; beyond-report.md)

- beyond_catalogue.parquet: per catalogue shape (373): rings, edge kinds, lambda_2, smallest symmetric eigenvalue and its gap, the slowest
  symmetric drawing's ring weights (positive flag, max/min ratio), uniqueness count u, one-orbit rule, two-parts result; for 3D and 4D shapes
  Izmestiev's matrix of the uniform shape (X) and of the drawing (R): balance residual, inertia [positive, zero, negative], proportionality
  error against lambda_2 I - L.
- beyond_shapes.parquet: per shape outside it (247 rows; families A no mirrors needed, B products, C Catalan solids, D corners of regular
  shapes linked at one distance, disconnected classes listed without spectra): group order found and expected, edges, corner kinds, fixed
  dimensions, symmetric dimension, split (commutant dimension), edge kinds, lambda_2 and multiplicity, symmetric eigenvalues, P, u, the
  drawing's status (same network / different network / flat / tie) and scalars, Izmestiev results, two-parts counts; for D the link angle,
  links per corner, obtuse rule and the coordinates' eigenvalue.
- beyond_checks.json: B1-B10, C1-C4 (C3 failed, kept), the prism and antiprism Izmestiev ratios at three heights, the twisted control and the
  generic-code control per 3D shape.

## Why the open shapes hold (scripts/open_data.py; docs/symmetry/open-predictions.md; open-report.md)

- open_grid.parquet: grand antiprism, every weighting of its three edge kinds on the triangle with step 1/60 (1,711 points): weights, P,
  lambda_2 and multiplicity, smallest symmetric eigenvalue, the ring-against-ring pattern's eigenvalue and its share of the slowest pattern,
  next eigenvalue.
- open_coarse.parquet: the same on step 1/20 (171 points) with whether the slowest symmetric drawing is a convex copy.
- open_curve.parquet: the grand antiprism's 360 symmetric drawings: convex copy or not; for the 90 convex ones their Izmestiev weights
  (normalised), P there, and whether the slowest drawing is that drawing.
- open_samples.parquet: per sampled weighting of the controls (three Wythoff shapes, snub cube) and of the A4+, B4+, F4+ orbits: weights, P,
  lambda_2, multiplicity, smallest symmetric eigenvalue, convexity where computed, ring-weight positivity for Wythoff controls.
- open_checks.json: O1-O7 (all held; O6 and half of O5 vacuously) and the read: thresholds, margins, per-orbit summaries, and the
  unregistered starvation read (every minimal cut set of edge kinds starved to 0.1, 0.01, 0.001).

## The slowest drawing page (scripts/drawings_data.py, drawings_page.py; docs/symmetry/drawings-predictions.md, drawings-report.md)

- drawings.json: 34 shapes shown on docs/symmetry/slowest-drawing.html: corners of the shape (X) and of its slowest drawing (D), edges and
  edge kinds, lambda_2, multiplicity, P, drawing status, edge lengths per kind, Izmestiev max/min weight ratios, symmetry counts; and
  checks G1-G3 (all held).

## Why the slowest symmetric drawing stays convex without mirrors (scripts/convexity_data.py, convexity_amendment.py, convexity_amendment2.py)

Predictions and two amendments: docs/symmetry/convexity-predictions.md. Report: docs/symmetry/convexity-report.md.
- convexity_groups.parquet: per Coxeter group (23, rank 3-8): the regression lemma's worst coefficient and zero count, and the omnisnub test
  (2,200 weightings: failures, smallest margin inside the chamber, how often the fastest drawing left it).
- convexity_checks.json: K1-K6 after the K4 fix, with K3 (omnisnub orbits), K4 (arcs) and K5 (Catalans) details;
  convexity_checks_firstrun.json: the first run, with the buggy K4.
- convexity_amendment.json: KA1 (failed, premised on the K4 bug), KA3 (held), the walk to the phantom arc end.
- convexity_logmap.parquet: grand antiprism, 2,401 weightings on a log scale (the end kind fixed at 1): drawing angle, P, lambda_2,
  multiplicity, and convexity by exact hulls (KB2).
- convexity_amendment2.json: KB1 (convex range = arc, 0.02-degree scan) and KB2, and the single-kind drawings.

## Izmestiev's matrix in dimensions 5-8 (scripts/izmestiev_high.py; docs/symmetry/izmestiev-high-predictions.md, izmestiev-high-report.md)

- izmestiev_high.parquet: per catalogue shape of dimension 5-8 (317): degree, edge kinds, one-orbit rule, lambda_2; for the uniform shape (X_) and
  the slowest symmetric drawing (R_): balance residual, inertia test (positive top, kernel residual, largest eigenvalue on the rest), weight
  ratio across kinds, spread within kinds, facets at a corner, largest polar face; for R also diagonal/weight against lambda_2 - degree.
- izmestiev_high_checks.json: I1-I4 (all held after amendment 1); izmestiev_high_firstrun.parquet and izmestiev_high_checks_firstrun.json: the
  first run, where I2's eigenvalue counting failed.

## The note's independent review (scripts/review_checks.py; docs/symmetry/review-predictions.md, review-report.md)

- review_checks.json: RV1-RV4 (all held after amendment 1); review_checks_firstrun.json: the first run, where RV3 failed on a check bug.
- review_closed_form.parquet (rerun; review_closed_form_firstrun.parquet is the first run): per 3D/4D catalogue shape and ring-value setting
  (uniform, random0-2; 224 rows): construction, ring values a, edges per type m, corners, edges, closed-form error, balance residual, spread
  within types, kappa, edge entries per type, diagonal; for the weights c_i = beta_i/(m_i a_i): lambda_2, multiplicity, residual, gap.
- review_uniform_criterion.parquet: all 373 catalogue shapes: construction, rings, m, S m, its relative spread, proportional or not, and the
  one-orbit rule.

## Exact certificate for the grand antiprism (scripts/certify_ga.py; docs/symmetry/certificate-predictions.md, certificate-report.md)

- certificate_ga.json: C1-C6 (all held) with the exact values (a, b, Delta, the quartic of theta_2, the two squared edge entries in K).
- certificate_ga_firstrun.json: the first run, all held, but the ratio was evaluated coefficient by coefficient in floating point and lost
  four digits (1.569449 instead of 1.569171); values are now evaluated to 60 digits.

## Exact certificates for the A4+, B4+, F4+ orbit polytopes (scripts/certify_orbits.py; docs/symmetry/certificate-4d-predictions.md, certificate-4d-report.md)

- certificate_orbits.json: per group, D1-D6 (all held): group order, seed hull (f-vector, facet sizes, edges = G+), the characteristic
  polynomial of T and its factors, theta_2, exact inertia counts, the theta_2-realization's hull, and the exact squared Izmestiev entries per
  pair (i, j) with the max/min ratio.

## The exact factor 2 (scripts/factor2_checks.py; docs/symmetry/factor2-predictions.md, factor2-report.md)

- factor2_checks.json: F1 (formula against all-facet Izmestiev matrices, 20 random points each of A4, B4, F4, D4: worst error, cells around
  each edge type, the reciprocal rule's error), F2 (the formula exactly at the theta_2-drawings of A4+, B4+, F4+, with x_i/x_1), F3 (flip
  equalities exactly), F4 (the reciprocal rule fails).

## Question 3.20 in dimensions 3 and 4 (scripts/certify_snubs.py; docs/symmetry/snubs-predictions.md, snubs-report.md)

- snubs_checks.json: U2 (duoprisms) and, for the snub cube, snub dodecahedron and snub 24-cell: (a) the uniform polytope (equal edges,
  certified hull, f-vector, facet sizes), (b) the characteristic polynomial of T, theta_2's minimal polynomial and value, (c) exact
  inertia counts, (d) the theta_2-realization's hull and the face comparison; read: whether the uniform snub is itself theta_2-spectral.

## The closed form in every rank (scripts/rankd_checks.py; docs/symmetry/rankd-predictions.md, rankd-report.md)

- rankd_checks.json: G1 (formula vs vertex-local Izmestiev totals, 11 groups of rank 4-6, worst error, facets at a corner, (E) by the
  tangent cone), G2 (explicit weights: multiplicity, residual, gap), G3 (D4's theta_2-drawing: equal per-edge entries), G4 (rank-3
  control, FAILED: the formula holds for every pair, errors listed).

## The face structure of generic rotation-orbit polytopes (scripts/structure_checks.py; docs/symmetry/structure-predictions.md, structure-report.md)

- structure_checks.json (rerun after amendment 1): P1 (exact key inequality over all of W), P2 (edges and facets at 30 scan points per group;
  facet count failed at 9 near-wall points), P3 (Proposition 6.3 near the walls). structure_checks_firstrun.json: the first run's log rows
  (it crashed on B5 before writing output).

## Lean as a second check (lean/check.sh; docs/symmetry/lean-predictions.md, lean-report.md)

- lean_check.log: the final run of lean/check.sh: L1 build, L3 axioms of the 13 theorems, L2 statement comparison with commit 311141d,
  L4 leanchecker replay, nanoda's check of the export (with its printout of the 13 statements and the three axioms), the Lean kernel on
  the same export, the axiom scan L4(d), and amendment 1's controls T1 (wrong proof: both reject) and T2 (stray axiom: nanoda and the
  scan reject, leanchecker --from-export accepts). It covers all 22 theorems, including the star theorem
  (docs/symmetry/lean-star-report.md): LS1-LS4, the 12 star definitions unchanged since ec2de9a, nanoda on the export of all 22.

## The two leads (scripts/leads_checks.py; docs/symmetry/leads-predictions.md, leads-report.md)

- leads_checks.json: A1 (exact identities for stars with k = 1-5 leaves, symbolic cosines: T on leaves, centre and u, characteristic
  polynomial, identity (iii)), A2 (k = 2: the -1 eigenvector and characteristic polynomial), B (exact D values; closed forms against the
  stored minimal and characteristic polynomials), C (the actual snub graphs: theta_2 and multiplicity, eigen-field residuals, the
  triality plane, the -1 drawings), D1 (antiprisms n = 3-12), D2 (folding A5 -> B3, E6 -> F4), D3 (20 random real stars), and the
  path diagrams' T eigenvalues (read).

## Galois twins (scripts/galois_checks.py; docs/symmetry/galois-predictions.md, galois-report.md)

- galois_checks.json: per graph (7) and per conjugate of theta_2: multiplicity, convexity by LP (extreme vertices, graph edges on the
  hull), distinct vertices, squared edge lengths by type; for the 3D snubs, face and vertex-figure windings; G5's exact ratios in
  Q(theta_2) (coefficients), predicted against measured, and the two controls; the verdicts G1-G6.
- galois_drawings.json: the 3D snubs' drawings from every conjugate (coordinates), edges with types, and faces.

## The ladder, stage 1 (scripts/ladder_predict.py, scripts/ladder_data.py; docs/symmetry/ladder-predictions.md, ladder-report.md)
- ladder_predicted.json: registered before the run (commit 496dc52). Per catalogue shape (373): the construction by its largest
  group, rings, diagram symmetries preserving them (aut_r), orbits r', exponents and the ones those symmetries fix, the predicted
  degree and layers of rung 1 (null for the omnitruncated 24-cell), and the same for every other construction.
- ladder_shapes.parquet: per shape (373): corners, edges (checked against the f-vector), layer dimensions against dim Harm_k,
  saturation, worst rank gap, rung-1 multiplicity, degree, layers and energy profile, rung-2 lowest layer and degree, the degree
  and lowest-layer sequences of all rungs, pure count, strict height, ordered pure prefix, complete flag, number of distances,
  design strength, the Delsarte-Goethals-Seidel flag and its check (l4, JSON).
- ladder_eigenspaces.parquet: per shape and rung (every distinct frequency): frequency, multiplicity, lowest layer, degree, pure,
  beyond-cap flag, supported layers, energy in every layer, coverage.
- ladder_checks.json: verdicts L1-L4 and the read-only summaries. ladder_run.log: the run's progress lines and summary.

## The ladder, stage 2 (scripts/ladder2_data.py, scripts/mckay_ladder.py; docs/symmetry/ladder2-predictions.md, ladder2-report.md)
- ladder2_shapes.parquet: per shape whose group has at most 51,840 elements (266): group, construction, corners, conjugacy
  classes, ring symmetry, saturation and top layer, the N1 control flags, eigenspace counts (irreducible, reducible rungs),
  representations found, N2 failures (JSON: dimension, copies on the corners, copy layers, fake degrees, rungs), N3 failures.
- ladder2_eigenspaces.parquet: per shape and rung (9,129): frequency, multiplicity, <chi, chi>, supported layers, pure, and for
  irreducible eigenspaces the copies on the corners, copy layers, fake degrees (Molien) and the N2/N3 verdicts.
- ladder2_checks.json: verdicts N1-N3 and the read-only summaries. ladder2_run.log: the run's progress lines and summary.
- mckay_ladder.json: for Q8, 2T, 2O, 2I (16-cell, 24-cell, 288-cell, 600-cell): every irreducible representation's dimension,
  McKay distance, first Sym^k degree, block eigenvalue, frequency and multiplicity; the checks; for 2O the weight-ratio ranges
  where lambda_2 is the coordinates and where the whole ladder is in McKay order.

## The ladder, stage 3 (scripts/ladder3_data.py; docs/symmetry/ladder3-predictions.md, ladder3-report.md)
- ladder3_shapes.parquet: per type-A shape (155): construction, n, the corner's coordinate pattern mu, corners, saturation, top
  layer, layer dimensions and their match with stage 1, Kostka totals check, worst rounding, mismatches (JSON; none).
- ladder3_layers.parquet: per shape and representation lambda present (1,459): dimension, Kostka number, observed copies per
  layer, predicted copies per layer (coefficients of the cocharge Kostka-Foulkes polynomial), copies beyond the top layer, match.
- ladder3_checks.json: verdicts K1 (control) and K2. ladder3_run.log: the run's progress lines.

## The ladder, stage 4 (scripts/springer_needed.py, springer_export.jl, ladder4_compare.py; docs/symmetry/ladder4-*.md)
- springer_predicted.json: registered with the predictions (commit ab1ec38), from Chevie.jl. Per Weyl-group variant (B as SO and
  Sp, F4 in both orientations): character names and degrees, and per catalogue ring string the Levi (Chevie numbering), the class
  of its regular unipotent, dim B_u, the component group, the graded multiplicity of every character in H*(B_u)^{A(u)}, and the
  Hilbert series.
- ladder4_shapes.parquet: per shape and variant (492): class, dim B_u, component group and whether it acts trivially, Springer
  Hilbert series, measured layers, match, first degree of difference.
- ladder4_checks.json: verdicts S1, S2 and the read-only summaries (matches by type and variant, B shapes matched by SO/Sp/both/
  neither, F4 by orientation).

## The ladder, stage 5 (scripts/ladder5_data.py; docs/symmetry/ladder5-predictions.md, ladder5-report.md)
- ladder5_results.parquet: per target vibration (the 89 pure ones of stage 2), test (a: unequal ring values; b: unequal edge
  weights) and seed (1-3): frequency, multiplicity, copy layers at the uniform corner and after the change, supported layers,
  beyond-cap flag, blend, pure, irreducible (b), smallest copy-layer share, ring values or edge weights used. 1,056 rows.
- ladder5_checks.json: verdicts P1, P2 and the read-only summaries. ladder5_run.log: the run's progress lines.

## The ladder, stage 6 (scripts/ladder6_data.py; docs/symmetry/ladder6-predictions.md, ladder6-report.md)
- ladder6_reps.parquet: per shape (266) and pooled irreducible representation present on the corners: dimension, copies, lowest
  frequency, mean frequency (eigenvalues) and trace-formula mean (deg - <chi, N>/m), lowest copy layer, full and edge reflection
  Casimirs, trivial and coordinate flags.
- ladder6_shapes.parquet: per shape: number of representations, multiplicity-free flag, Kendall tau of the frequency order against
  each yardstick (edge Casimir, Casimir, lowest copy layer, trace mean), pool completeness.
- ladder6_checks.json: verdicts O1-O3 and the read-only summaries. ladder6_run.log: the run's progress lines.

## The exponent law, proved (scripts/exponent_law_certify.py; docs/symmetry/exponent-law*.md)
- exponent_law_certificates.json: per catalogue shape (373): corners, r', the even exponents used, the dimensions reached by the
  orbit-power-sum witnesses against the largest possible (X1), the per-layer exact tests (gcd 1, or a Sturm count) and whether
  every predicted layer carries energy (X2), whether the eigenvalue was isolated exactly, and m_i; summary with X1, X2 and the F4
  flip check X3. exponent_law_run.log: the run's output.
- lean_check.log: now the full check of 26 Lean theorems, including the four exponent-law lemmas.

## The ladder, stage 7: why degree orders the ladder (scripts/ladder7_data.py; docs/symmetry/ladder7-*.md)
- ladder7_shapes.parquet: per catalogue shape (373):
  - delta, alpha, the vertex figure's moments mu_1..mu_14 and its design strength t_v;
  - F_k = delta(1 - P_k(alpha)) and the spread V_k, sigma_k from the vertex figure (k = 0..14);
  - the graph-side first and second moments and the zonal-harmonic residuals (k = 1..8);
  - for shapes with at most 1,000 corners, the degree-k spectral measure's weights, mean and variance;
  - the stabilizer's structure (rings, components of J, H_R, transitivity, type and d2 of W_J);
  - for one-orbit shapes with at most 2,000 corners, the number of stabilizer orbits and the orbital algebra's commutator.
- ladder7_pairs.parquet: every pair of stage 6's representations with lowest copy layers b < b2 <= 14 (27,625): both lowest
  frequencies, whether the degree bands F +- 2 sigma are separated, and whether the pair is inverted.
- ladder7_checks.json: verdicts V0-V6 and the read items. ladder7_run.log: the run's output.

## The exponent law for every Wythoffian polytope (scripts/exponent_law_all.py; docs/symmetry/exponent-law-all-*.md)
- exponent_law_all.json:
  - one record per ring set: 482 exceptional, and 3,020 of A3-A9, B3-B9 and D4-D9;
  - per record: r', the even exponents used, the witness dimensions against the largest possible (Z1), the per-layer exact
    tests with a floating-point margin, the verdict (Z2/Z4), the edge counts m_i and, for catalogue shapes, the comparison with
    exponent_law_certificates.json (Z3);
  - for type A: the block sizes, the agreement of p* with the weighted path (Z5) and phi's coefficients on the discrete
    orthogonal polynomials;
  - a summary.
- exponent_law_all_run.log: the run's output.
- exponent_law_all_diag.log: the diagnostics of scripts/exponent_law_all_diag.py (E7 gradient ranks at random ring values, the
  types of J, exact S(2m) for every failure).

## Two structural oddities (scripts/oddities_data.py, oddities_followup.py, oddities_pairs.py; docs/symmetry/oddities-*.md)
- oddities.json: verdicts Q0-Q2; per shape (four controls, F4:1010, E6:110010): corners, edge kinds, the order of the stabilizer
  of a corner in the edge-coloured graph's automorphism group (colour refinement and backtracking), |Aut|, W_J's order on the
  corners, the joint eigenspaces of the kind Laplacians with their per-kind eigenvalues, and multiplicities at two random
  weightings. oddities_run.log: the run's output.
- oddities_followup.json: per representation (dimension, multiplicity), the dimensions d of every kind eigenspace inside its
  multiplicity space, and for every choice of one eigenvalue per kind the counting bound and the actual joint dimension.
- oddities_pairs.log: commutators of the kind Laplacians and pairwise intersections for the oddities' representations.

## Type B and Kato's exotic Springer theory (scripts/exotic_springer.jl, exotic_compare.py, exotic_characters.py, exotic_rule.py; docs/symmetry/exotic-*.md)
- exotic_springer.json: for W(B_n), n = 3..8, Chevie's character names, degrees, b-values and fake degrees, and for every orbit
  (character) the graded multiplicity of every character in the exotic fibre's cohomology and its Hilbert series.
  exotic_springer_run.log: the run's output.
- exotic_classes.json: Chevie's class names (a.b = positive cycles a, negative cycles b), centralizer orders and character values
  for B3-B6.
- exotic_checks.json: verdicts X1-X4 (Hilbert-series matches for the 127 type-B shapes).
- exotic_characters.json: X4' and X5. Per shape (87, n <= 6): the layers' decomposition into irreducible characters, the top
  character, the orbits whose graded character agrees, and the block structure. exotic_characters_run.log: the run's output.
- exotic_rule.json: X6, the block rule's orbit and its Hilbert-series check for the 40 shapes of B7 and B8.

## Type B exotic Springer, the proof attempt (scripts/exotic_rows.jl, exotic_proof.py; docs/symmetry/exotic-proof-*.md)
- exotic_rows.json: for W(B_n), n = 3..9, Chevie's character parameters (pairs of partitions), b-values, and the exotic
  Lusztig-Shoji rows (∅; ν) (graded multiplicity of every character) for every partition ν of n. exotic_rows_run.log: the Int128
  run, ending with B10's overflow.
- exotic_proof.json: C1 (T1's formula against the 43 z = 0 shapes with n <= 6), C2 (the 93 rows against T1's formula), C3 (T2's
  layer dimensions against stage 1 for the 22 shapes with a zero block and n <= 5). exotic_proof_run.log: the run's output.

## Type B exotic Springer, the proof attempt, part 2 (scripts/exotic_rows_modp.jl, exotic_proof_2.py; docs/symmetry/exotic-proof-2-*.md)
- exotic_rows_modp.json: the same rows as exotic_rows.json for n = 3..10, computed mod p = 2^31 - 1 by evaluation at many values
  of q and interpolation; per group a record (values used, check failures, largest coefficient, for n <= 9 the comparison of
  every entry with Chevie's exact result). exotic_rows_modp_run.log: the run's output.
- exotic_proof_2.json: section D1 (the 42 rows of B10 against T1's formula), D2 ((a) Hall polynomials against subspace counts
  over F_2, F_3, F_5; (b) Achar-Henderson's Proposition 5.8 at v = 0 against the rows, n = 3..10), D3 (the 56 zero-block ring
  sets with n <= 6 against the block rule's exotic row, with per-k layer dimensions; the control on 44 catalogue shapes) and
  D3_read (the generalised Hall polynomials solved from the rows, orbit counts, and Achar-Henderson's counts at q = 2, 3, 5).
  exotic_proof_2_d1_run.log, _d2_run.log, _d3_run.log, _d3read_run.log: the runs' output.

## Type B exotic Springer, part 3: Shoji's modules (scripts/exotic_modules.py, exotic_rows_modp.jl at1; docs/symmetry/exotic-proof-3-*.md)
- exotic_at1.json: for W(B_n), n = 3..10, every exotic row at q = 1 (`at1`, row = orbit, column = character) and the fake degrees'
  lowest coefficients (`fake_lowest`), besides the rows (∅; ν). exotic_at1_run.log: the run's output.
- exotic_modules.json: M0 (Specht derivative closures against Garsia-Procesi dimensions, nu |- n <= 6), M1 (multiplicity one,
  n = 3..10), M2 (per ring set with n <= 6: the derivative closure of V^xi against the corners' ring, piece by piece), M3
  (identity (I) for 408 block structures, n = 3..10). exotic_modules_m0_run.log to _m3_run.log: the runs' output. Section CK (part 4,
  docs/symmetry/exotic-proof-4-*.md): CK1 (one nonzero block, 27 shapes) and CK2 (extreme pieces, 111 block structures) against the
  exact rows, n <= 8; exotic_modules_ck_run.log.

## Type D, stage 1 (scripts/typeD_data.py; docs/symmetry/typeD-*.md)
- typeD.json: PD1 (per catalogue type-D shape: the Hilbert series from the pair decomposition against the measured layer
  dimensions) and PD2 (per D_n ring set with one fork node ringed, 4 <= n <= 6: per pair size k the dimensions of the pair piece
  gr_F C[Y] by degree against x^S(R_Y/y_{S^c}) + x^{S^c}(R_Y/y_S), and the full Hilbert series). typeD_pd1_run.log, typeD_pd2_run.log.
- typeD2.json: stage 2 (scripts/typeD_stage2.py; docs/symmetry/typeD-2-*.md). Section odd: per ring set with n = 3, 5, 7 (|Y| <= 210)
  the graded W(B_n)-character of the half orbit's ring and the matching exotic rows; section even: per ring set with n = 4, 5, 6 the
  multiplicities of the ring induced to W(B_n), the mixing events per pair, and the matching induced exotic rows.
  typeD2_odd_run.log, typeD2_even_run.log.
- typeD3.json: stage 3 (scripts/typeD_stage3.py; docs/symmetry/typeD-3-*.md). Section odd: per ring set (T1 in-sample, T2 out of
  sample) the rule's maximal set M(nu), the computed top degree and top piece, and the matching exotic rows; section even: per ring
  set (T3, T4) M(nu), the matching induced rows, and for very even nu (T5) the top dimension and the tau-asymmetric classes; section
  even_top_read: the refined top-degree statement for all 40 even ring sets. Run logs typeD3_odd_run.log, typeD3_even_run.log,
  typeD3_even_top_read.log.
- typeD4.json: stage 4 (scripts/typeD_stage4.py; docs/symmetry/typeD-4-*.md). Per odd ring set (n = 3, 5; n = 7 with |Y| <= 840;
  n = 9 with |Y| <= 504):
  - M(nu), and the closure's and the ring's dimensions (G1);
  - for ties, the summed exotic rows minus the ring's character (R1);
  - the lower orbits' presence in their own degree (R2).
  Section read: the join rule per tie ring set, and the lower orbits against the rows of M(nu) and the order on lambda'. Logs
  typeD4_run.log and typeD4_read.log.
- Type D, stage 5 (scripts/typeD_stage5.py; docs/symmetry/typeD-5-*.md):
  - typeD5.json: the judgement (J1 per ring set with the surviving terms, J2 per pair, J3 per ring set, R1).
  - typeD5_ring.json: per ring set (n = 9 ties with 504 < |Y| <= 2520; n = 11 with |Y| <= 1320), the pieces Q[(k, e)] and the graded
    W(B_n)-character.
  - typeD5_closures.json: per nu and prime, for the tied maximizers and their joins, the closure dimensions by piece, the pair
    checks (join contained, dimension identity) and the dimensions of the sum over M(nu).
  - typeD5_gate.json: the B11 rows' checks. typeD5_b11_selection.json: the rows J1 needs.
  - exotic_rows_b11_sel.json: W(B_11) (scripts/exotic_rows_modp.jl ... 11 0 selrows typeD5_b11_selection.json 11): the rows (∅; ν)
    and the 44 selected graded rows ("lambda|mu"), mod p, with the script's checks.
  - Logs: typeD5_selfcheck.log, exotic_rows_b11_run.log, typeD5_ring_run.log, typeD5_closures_run.log, typeD5_gate_run.log,
    typeD5_judge_run.log.
- Type D, stage 6 (scripts/typeD_stage6.py; docs/symmetry/typeD-6-*.md):
  - typeD6_p0.json, typeD6_p1.json: per nu (81, n = 2..11, |Y| <= 840) and prime, every orbit's closure dimensions by piece
    "k,e", the failures of K1 (generator membership), K2 (incomparable pairs) and K3 (antichains), and R1 (graded pieces over the
    covers).
  - typeD6.json: the judgement, and per nu the modules' dimensions, the graded pieces and the covers.
  - Logs: typeD6_p0_run.log, typeD6_p1_run.log, typeD6_judge_run.log.
- typeD7.json: stage 7 (scripts/typeD_stage7.py; docs/symmetry/typeD-7-*.md):
  - C1: covers of Xi(nu), nu |- n <= 16;
  - C2: the local identity with its constant c, for 1 <= i <= j <= 6;
  - C3: the step on the real root products, n <= 6;
  - C4: the chain-shaped nu of stage 6's domain.
  Log: typeD7_run.log.
- typeD8.json: stage 8 (scripts/typeD_stage8.py; docs/symmetry/typeD-8-*.md). Per nu (47, n = 2..8, |Y| <= 420) and orbit: the
  graded character of G_xi (characters by traces on the closures), its dimension and Hilbert series, the covers, P1 (ch H^xi =
  exotic row) and P2 (swap twist). Log typeD8_run.log.
- typeD9.json: stage 9 (scripts/typeD_stage9.py; docs/symmetry/typeD-9-*.md). Per orbit of stage 8's domain: the sign-pattern sizes k
  present at the top y-degree, the number of constituents there, and Q1 (lemma L). Log typeD9_run.log.
- typeD10.json: stage 10 (scripts/typeD_stage10.py; docs/symmetry/typeD-10-*.md). Per two-row nu (36, n <= 12): V1, V2, R2, and
  every label of the bottom (alpha, beta, degree, y-degree k, number of orbits containing it, maximal orbits, level). Log
  typeD10_run.log.
- typeD11.json: stage 11 (scripts/typeD_stage11.py; docs/symmetry/typeD-11-*.md). The level formula against stage 10's levels:
  counts in and out of sample, per nu, and any failures (none). Log typeD11_run.log.
- typeD12.json: stage 12 (scripts/typeD_stage12.py; docs/symmetry/typeD-12-*.md). Z1 (the construction, per case: nonzero, inside
  H^xi, exact span), Z2 (combinatorial facts on stage 10's labels), Z3 (bounds on type-product spans, n <= 6). Log typeD12_run.log.
- typeD13.json: stage 13 (scripts/typeD_stage13.py; docs/symmetry/typeD-13-*.md). Y1, Y2, Y4 and the control C1 on stage 10's
  labels; Y3 (labels from two-variable Schur products, levels by search, the twist and corollaries, every two-row nu with
  n <= 40): counts per n and any failures (none). Log typeD13_run.log. Reads (scripts/typeD_stage13_reads.py) in
  typeD13_reads.json: R1 label sets against stage 10, R2 planted errors, R3 case counts and fixed points.
- typeD14.json: stage 14 (scripts/typeD_stage14.py; docs/symmetry/typeD-14-*.md). D8: E1 and E2 on stage 8's computed pieces,
  with the levels of every repeated label's copies; D10: E3-E5 on the Moebius sums of exotic rows for every nu with n <= 10, R1
  per nu (labels, repeats, largest multiplicity) and examples of levels for n <= 7. Log typeD14_run.log. Reads
  (scripts/typeD_stage14_reads.py) in typeD14_reads.json: repeats against rows, spread of the levels, first incomparable
  levels, the (a, 1, 1) pairs.
- typeD15.json: stage 15 (scripts/typeD_stage15.py; docs/symmetry/typeD-15-*.md). For nu = (a, 1, 1), a = 2..10: the route rule
  against the closures' characters (F1, F1'), the true graded pieces (F2), the pairs (F3), the exotic rows (F4), and the triple
  tables computed from nu = (1, 1, 1). Log typeD15_run.log.
- typeD16.json: stage 16 (scripts/typeD_stage16.py; docs/symmetry/typeD-16-*.md). Z1 (the model against the closures), Z2 (the
  route rule in the model, n <= 16), Z3 (the degree-2 tables), Z4 (copy levels closed under joins). Log typeD16_run.log.
- typeD17.json: stage 17 (scripts/typeD_stage17.py; docs/symmetry/typeD-17-*.md). The general route count against the exotic rows
  for every nu with n <= 10: G0, G1, G2 by kind of nu, per-nu agreement, first failures. Log typeD17_run.log. Reads
  (scripts/typeD_stage17_reads.py) in typeD17_reads.json: the failures at n = 5, shortfall sizes, by long D-columns, by m.
- typeD18.json: stage 18 (scripts/typeD_stage18.py; docs/symmetry/typeD-18-*.md). K1 (the general model against the closures),
  K2 (min(m, R_real) with blocks), per-nu agreement, block details for the two smallest failures. Log typeD18_run.log.
- typeD19.json: stage 19 (scripts/typeD_stage19.py; docs/symmetry/typeD-19-*.md). L1 (the level rule against the exotic rows,
  n = 8..10, with the look's range n <= 7 kept apart), L2 (consistency of the level), L3 (ungraded one-part orbits), L1 by where
  the vector sits, R1 (stage 17's remainder by kind of nu and by vector), R2 (levels decided by later blocks). Log typeD19_run.log.
- typeD19_look.json: the look before registration (scripts/typeD_stage19_look.py, n <= 7 only): every rule tried, with its score.
  Log typeD19_look_run.log.
- typeD20.json: stage 20 (scripts/typeD_stage20.py; docs/symmetry/typeD-20-*.md). P1 (the top-orbit formula against the
  exotic rows, n <= 11), P2 (identity (E), one section per n, n <= 12), P3-P4 (stage 19's rule and Theorem C on the complete
  n = 11 table). Logs typeD20_p1_run.log, typeD20_p2_run.log, typeD20_p2b_run.log, typeD20_p34_run.log.
- exotic_rows_all11.json: every graded exotic row for W(B_n), n = 3..11 (mod p, scripts/exotic_rows_modp.jl ... 11 6 allrows, stage 20; B11 has 752 characters and no check failures; its rows for n <= 10 equal exotic_rows_all10.json); exotic_rows_all11_run.log.
- typeD21.json: stage 21 (scripts/typeD_stage21.py; docs/symmetry/typeD-21-*.md). W1, W2 and the block-count read per n,
  8 <= n <= 11. Logs typeD21_run.log (n = 8 to 10) and typeD21_n11_run.log. typeD21_look.json: the look, n <= 7.
- typeD22.json: stage 22 (scripts/typeD_stage22.py; docs/symmetry/typeD-22-*.md). H1 (the hook module formula against the
  n = 11 table), H2 (N_2 for hooks), H3 (the smallest single letter), H4 (Theorem 5's steps), H5 (the exchange's charge
  differences). Log typeD22_run.log. typeD22_look.json: the look (scripts/typeD_stage22_look.py).
- typeD23.json: stage 23 (scripts/typeD_stage23.py; docs/symmetry/typeD-23-*.md). S1-S11 (the charge moves, Jing on Schur
  functions, the strip sums, the zeros' shape rule and identity, (E) at n = 13 for two long columns, averaging over extensions
  over F_2, F_3, F_5, the strata on both sides, the first-block formula against the n <= 11 exotic rows) and the reads (stage
  17's remainder split by what is proved), and reads_split3 (added after the report: the open failures at three or more long
  columns, 4,427 at first-block orbits with 1 <= d <= nu_2 - 2 and 18,395 at later blocks and joins). Logs typeD23_a_run.log
  (S1-S6, S8, S9, S11) and typeD23_b_run.log (S10, S7).
- exotic_rows_all10.json: every graded exotic row for W(B_n), n = 3..10 (mod p, scripts/exotic_rows_modp.jl ... 10 6 allrows,
  stage 14; rows for n <= 9 identical to exotic_rows_all9.json); exotic_rows_all10_run.log.
- exotic_rows_all9.json: every graded exotic row for W(B_n), n = 3..9 (mod p, scripts/exotic_rows_modp.jl ... 9 2 allrows);
  exotic_rows_all9_run.log. exotic_classes_78.json: class data of W(B_7), W(B_8) (scripts/exotic_classes_78.jl).
