# The ladder, stage 7: why degree orders the ladder. Report

2026-12-14. Michael: "back to the good stuff - research", then all four directions offered; this is the first.

**Records**
- Predictions: docs/symmetry/ladder7-predictions.md, commit b06d1c2, before any stage-7 code ran.
- A trial of the machinery on six shapes ran after registration, without writing anything: the cube, icosahedron, dodecahedron,
  truncated icosahedron, 24-cell and 600-cell. The predictions were not changed.
- Script: scripts/ladder7_data.py. About one minute on two cores; the heat guard never paused it.
- Data:
  - data/symmetry/ladder7_shapes.parquet: one row per shape;
  - ladder7_pairs.parquet: 27,625 pairs of representations;
  - ladder7_checks.json and ladder7_run.log.

## Result: 5 of 7 held

| | Check | Result |
|---|---|---|
| V0 | λ₂ ≤ δ(1 − α), with equality exactly for the one-orbit shapes | **held**: 373 of 373, equality in exactly the 92 one-orbit shapes |
| V1 | control: the mean law, read off the spectrum | held: 223 shapes × 8 degrees, worst relative error 4·10⁻¹⁵ |
| V2 | control: the spread law (vertex figure = graph = spectrum) | held: worst 5·10⁻¹⁵ |
| V3 | exact rungs exactly where the vertex figure is a design | **failed as worded**: 15 cases are exact beyond the design strength, all at special angles. The precise form held in all 2,984 cases |
| V4 | the vertex figure's design strength from the stabilizer | **failed in (b)**: two accidental 2-designs, one family. (a) and (c) held |
| V5 | complete ladders are Gelfand pairs | **held**: 46 of 46, worst commutator 4·10⁻¹⁶ |
| V6 | the bands explain the inversions | **held**: none of 4,747 separated pairs is inverted; all 1,117 inversions are between overlapping bands |

## The answer, in plain terms

**On a sphere, degree orders the vibrations exactly.** On the corners of a uniform polytope it does so on average, and the vertex
figure says how tightly.

1. **The mean law.** On every uniform polytope, the harmonic polynomials of degree k vibrate, on average, at exactly
   F_k = δ(1 − P_k(α)).
   - δ is the number of neighbours and α the cosine of the angle an edge subtends at the centre.
   - P_k is the Gegenbauer polynomial of the sphere.
   - So F_k is the sphere's own response at that angle.
   - F_k increases with k, through every layer stage 1 computed, in 350 of 373 shapes.
2. **The spread law.** How widely the degree-k vibrations scatter around F_k is set by the vertex figure alone. It is zero when
   the neighbours of a corner form a spherical design strong enough for degree k, and it grows with k beyond that.
3. **Exact rungs.** Where the spread is zero, every degree-k harmonic is an exact vibration at frequency F_k. Three cases give
   this:
   - the 600-cell's degrees 0 to 5, because its vertex figure, the icosahedron, is a 5-design;
   - the Gosset polytopes;
   - the 24-cell's degrees 0 to 3.
4. **Inversions.** They happen only where the bands F ± 2σ of two degrees overlap. At the same distance in degree, pairs whose bands
   are separate were never inverted, while overlapping pairs were:

| degree gap | pairs | separated | inversions, overlapping pairs | inversions, separated pairs |
|---|---|---|---|---|
| 1 | 6,553 | 188 | 756 (11.9%) | 0 |
| 2 | 6,020 | 342 | 253 (4.5%) | 0 |
| 3 | 4,869 | 528 | 81 (1.9%) | 0 |
| 4 to 6 | 8,067 | 2,271 | 27 | 0 |
| 7 to 13 | 2,116 | 1,418 | 0 | 0 |

If the degree gap alone set the odds, about 58 separated pairs would have been inverted; none was. So the bands, computed from the
vertex figure alone, carry the information.

## The theorems

Setting:
- X ⊂ S^{d−1} is finite, with a δ-regular graph whose edges all have ⟨x, y⟩ = α.
- At a corner x, each neighbour is y_i = αx + βz_i, with β = √(1 − α²) and z_i a unit vector orthogonal to x.
- M_k = [P_k(⟨x, y⟩)] over X.
- w_k(λ) = tr(E_λM_k)/|X|, where E_λ are the eigenprojections of the adjacency matrix A.

**Theorem 7.1 (mean law).** w_k is a probability measure on the spectrum of A with mean δP_k(α).
- *Proof.*
  - By the addition theorem, M_k = h_k⁻¹ Σ_b Y_bY_bᵀ over an orthonormal basis of the degree-k harmonics. So M_k is positive
    semidefinite, and tr(E_λM_k) = tr(E_λM_kE_λ) ≥ 0.
  - The weights sum to tr(M_k)/|X| = 1.
  - Σ_λ λ·tr(E_λM_k) = tr(AM_k) = Σ_x Σ_{y∼x} P_k(α) = |X|δP_k(α). ∎

**Theorem 7.2 (spread law).** If every corner's vertex figure has the same moments (for example, if the group acts transitively),
the variance of w_k is

    V_k = δ² Σ_{m=1..k} a_{k,m}(α) μ_m,      μ_m = δ⁻² Σ_{i,j} P_m^{(d−1)}(⟨z_i, z_j⟩) ≥ 0,

where P_k^{(d)}(α² + β²t) = Σ_m a_{k,m}(α) P_m^{(d−1)}(t).
- *Proof.*
  - The second moment is tr(A²M_k)/|X|. Since (A²)_{yy′} counts common neighbours, this is the average over x of
    Σ_{y,y′∼x} P_k(⟨y, y′⟩).
  - With ⟨y_i, y_j⟩ = α² + β²⟨z_i, z_j⟩, that sum is δ² Σ_m a_{k,m}μ_m.
  - a_{k,0} = P_k(α)², the average of P_k over the parallel at angle α. Subtract the squared mean. ∎
- Gegenbauer's addition theorem gives a_{k,m}(α) = c_{k,m} β^{2m} P_{k−m}^{(d+2m)}(α)², with c_{k,m} > 0. In the run every
  a_{k,m} ≥ −4·10⁻¹⁵ and every μ_m ≥ −1.5·10⁻¹³.

**Theorem 7.3 (exactness).** The degree-k harmonics, restricted to X, all lie in one eigenspace of A if and only if V_k = 0. The
eigenvalue is then δP_k(α), so the Laplacian frequency is F_k. In particular this holds for every k ≤ t when the vertex figure is
a spherical t-design.
- *Proof.*
  - V_k = 0 if and only if w_k is a point mass.
  - Since M_k is positive semidefinite, tr(E_λM_k) = 0 forces E_λM_k = 0. So the span of the restricted harmonics, the column
    space of M_k, lies in the one remaining eigenspace.
  - If μ_1 = … = μ_t = 0, then V_k = 0 for k ≤ t. ∎

**Theorem 7.4 (design strength from the stabilizer).**
- The vertex figure at x₀ is a union of orbits of S = W_J ⋊ H_R. So μ_m = 0 whenever S has no nonzero invariant harmonic of
  degree m on x₀^⊥. Consequences:
  - t_v ≥ 1 if and only if the shape is one-orbit. By Theorem 7.3 with k = 1, where a_{1,1} = β² > 0, this says the coordinates
    are eigenvectors, which is the one-orbit rule.
  - If S acts irreducibly on x₀^⊥, then t_v ≥ 2 (Schur). This happens exactly when |R| = 1 and H_R permutes the components of
    J transitively.
  - If |R| = 1 and J is connected, then t_v ≥ d₂(W_J) − 1, since W_J has no invariants of degree below d₂ but |z|².

**Corollary (λ₂ bound).** λ₂ ≤ δ(1 − α), with equality exactly when the coordinates are eigenvectors.
- The coordinate functions are orthogonal to the constants, since Σx = 0. Their average Rayleigh quotient is F₁ (Theorem 7.1,
  k = 1).
- Combined with Theorem A and the one-orbit rule, equality holds exactly for the one-orbit shapes. V0 found this in all 373.

## What failed, and why

**V3: special angles.**
- The prediction said "exact if and only if the vertex figure is a k-design, with no special angles in the catalogue".
- There are special angles, and they come in the simplest shapes. In each case some moment μ_m is nonzero, but its coefficient
  a_{k,m}(α) = c·β^{2m}P_{k−m}^{(d+2m)}(α)² vanishes:

| shapes | α | exact beyond t_v at | the vanishing factor |
|---|---|---|---|
| tetrahedron, cube | ∓1/3 | k = 5 (t_v = 2) | P₂^{(9)}(±1/3) = (9t² − 1)/8 = 0 |
| octahedron and the cross-polytopes in dimensions 4 to 8 | 0 | k = 5 and 7 (t_v = 3) | P₁(0) = P₃(0) = 0, odd polynomials at 0 |
| icosahedron | 1/√5 | k = 8 (t_v = 4) | P₃^{(13)}(t) ∝ 15t³ − 3t vanishes at t² = 1/5 |

- The precise form, Theorem 7.3 (exact if and only if V_k = 0), agreed with the measured residuals in all 2,984 cases. The
  residuals were below 10⁻¹⁴ where exact and above 10⁻² where not.
- V3(b) held in all 135 tests: stage 1's eigenspace at frequency F_k holds all of layer k whenever k ≤ t_v.

**V4(b): two accidental 2-designs, one family.**
- B6 ringed at node 4 and B8 ringed at node 5 have reducible stabilizers, yet their vertex figures are 2-designs.
- In coordinates the corner is (1, …, 1, 0, …, 0), with k ones among n = 2k places. Its vertex figure has two parts:
  - an A_{k−1} part with second moment 1/k per dimension;
  - a B_k part with 1/(n − k) per dimension.
- These are equal exactly when n = 2k. For k = 2 the shape is the 24-cell, which the catalogue builds from F₄, where the action is
  irreducible.
- So the rule needs this one family added: B_{2k} ringed at ω_k.
- V4(a) held: t_v = 0 in exactly the 281 multi-orbit shapes. V4(c) held in all 34 shapes in scope.

## Read, not predicted

**Exact spectra from the vertex figure alone.** These are the shapes with t_v ≥ 3. Adjacency eigenvalues δP_k(α) for the exact
degrees k:

| shape | corners, δ | t_v | exact degrees | adjacency eigenvalues |
|---|---|---|---|---|
| 24-cell | 24, 8 | 3 | 0–3 | 8, 4, 0, −2 |
| 600-cell | 120, 12 | 5 | 0–5 | 12, 9.708, 6.472, 3, 0, −2 |
| 2_21 (E6, the Schläfli graph) | 27, 16 | 3 | 0–3 | 16, 4, −2, −2 |
| E6 root polytope | 72, 20 | 3 | 0–3 | 20, 10, 2, −2 |
| 3_21 (E7, the Gosset graph) | 56, 27 | 4 | 0–4 | 27, 9, −1, −3, −1 |
| E7 root polytope | 126, 32 | 3 | 0–3 | 32, 16, 4, −2 |
| 4_21 (E8 roots) | 240, 56 | 5 | 0–5 | 56, 28, 8, −2, −4, −2 |
| 2_41 (E8) | 2,160, 64 | 3 | 0–3 | 64, 48, 32, 18 |

These agree with stage 1's computed spectra, multiplicities included. For example:
- 2_21: 16, 4⁶, (−2)²⁰;
- 3_21: 27, 9⁷, (−1)²⁷, (−3)²¹;
- 4_21: 56, 28⁸, 8³⁵, (−2)¹¹², (−4)⁸⁴. Here degree 4 is exact as well, since t_v = 5.

A repeated value means a higher degree folds onto a lower layer on these few corners. In the E6 and E7 root polytopes, the
eigenvalue −4 (degree 4) lies beyond t_v = 3 and is not given by the formula.

**Distribution of t_v.**

| t_v | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| shapes | 281 | 54 | 23 | 11 | 2 | 2 |

**Gelfand pairs and complete ladders.** The orbital algebra was computed for 88 one-orbit shapes with at most 2,000 corners:
- 71 are Gelfand pairs;
- all 46 complete ladders are among them;
- 25 Gelfand pairs are not complete. Among them are the cuboctahedron, the dodecahedron (its inversion), the A_n root polytopes,
  several B_n shapes, and the 8-cube, whose last rung lies beyond the computed layers;
- 17 are not Gelfand pairs:
  - the icosidodecahedron;
  - three F4 shapes, the rectified 24-cell among them;
  - three H4 shapes, the 120-cell among them;
  - A_n, E6 and E7 shapes ringed at inner nodes.

So being a Gelfand pair is necessary for a complete ladder but not sufficient. In a Gelfand pair every layer is a sum of pieces of
eigenspaces; what remains is whether eigenvalues of different layers coincide or cross.

**Separation per shape.** The smallest band separation over a shape's degrees says little on its own:
- it reaches 1 in only 16 shapes, and in 15 of them τ is undefined (too few representations);
- its Spearman correlation with τ over 251 shapes is 0.08.

The information is in the pairs (V6), not in a single number per shape.

## Literature (checked 2026-12-14)

- **Classical tools.** Funk–Hecke and Gegenbauer's addition theorem.
- **Related work found:**
  - Delsarte, Goethals and Seidel connect spherical designs to Gegenbauer polynomials and association schemes;
  - Terwilliger's balanced set condition characterizes Q-polynomial distance-regular graphs through their spherical
    representations;
  - Steinerberger's graphical designs (arXiv:1803.02235) transfer the definition of a design to graphs.
- **Not found:**
  - the mean law;
  - the spread law in terms of the vertex figure's moments;
  - the exactness criterion from a vertex-figure design, for polytope graphs.
- The search was not exhaustive. Theorem 7.3's design case is a short consequence of Funk–Hecke and may be known; it should not be
  claimed as new without a further search.

## What it means

Stage 6 found that polynomial degree orders the rungs best. This stage says why, and how well:
- on average, degree k vibrates exactly as the sphere would at the edge angle;
- the vertex figure's distance from a design sets the scatter;
- inversions need overlapping scatter.

The exact parts are proved (Theorems 7.1 to 7.4). The ordering statement (V6) is a tested regularity, not a theorem: nothing yet
bounds how far a representation's lowest frequency can fall outside its degree's band.

Possible next steps:
- a bound of that kind, from the higher moments tr(A^pM_k), which the vertex figure's neighbourhoods also determine;
- the special angles as a list;
- Lean for Theorems 7.1 and 7.3, which are finite linear algebra once the addition theorem is granted.

## Reproduce

    OMP_NUM_THREADS=2 uv run python scripts/ladder7_data.py     # about one minute on two cores
