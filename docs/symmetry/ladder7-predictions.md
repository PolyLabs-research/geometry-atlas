# The ladder, stage 7: why degree orders the ladder. Predictions

2026-12-14. Michael: "back to the good stuff - research", then all four directions in the order offered; this is the first, why
polynomial degree orders the rungs. Written before any stage-7 code was run.

One look came first and is reported here: as a check of the idea, the 600-cell's adjacency spectrum was computed (120 corners).
Its first six eigenvalues and multiplicities are exactly 12·U_k(cos 36°)/(k+1) with multiplicity (k+1)², for k = 0 to 5 (12, 9.708,
6.472, 3, 0, −2), where U_k is the Chebyshev polynomial of the second kind; the other three (−2.472, −3, −3.708) are not of that
form. Nothing else was computed.

## The question

Stage 6 found that polynomial degree on the corners orders the rungs best (median Kendall τ 0.977), and stage 1 found 46 complete
ladders. On the sphere, degree orders the vibrations exactly: a harmonic polynomial of degree k is an eigenfunction of the sphere's
Laplacian with eigenvalue k(k + d − 2). The corners of a uniform polytope lie on a sphere, and every edge subtends the same angle.
How much of the sphere's law survives on the corners, and what decides where it breaks?

## The theory to be tested

**Setting.**
- X ⊂ S^{d−1}: the corners, scaled to the unit sphere.
- The polytope is uniform:
  - every edge has the same inner product ⟨x, y⟩ = α;
  - every corner has δ neighbours.
- A: the adjacency matrix. The Laplacian is δI − A.
- P_k = P_k^{(d)}: the Gegenbauer polynomial of degree k for S^{d−1}, normalized so that P_k(1) = 1 (Legendre for d = 3).
- M_k: the matrix [P_k(⟨x, y⟩)] over X. By the addition theorem it is Σ_b Y_b(x)Y_b(y)/h_k, over an orthonormal basis of the
  degree-k harmonics, so it is positive semidefinite with trace |X|.
- The **degree-k spectral measure** is w_k(λ) = tr(E_λ M_k)/|X|, with E_λ the eigenprojections of A. It is a probability measure on
  A's eigenvalues and says where the degree-k harmonics vibrate.

**H1 (the mean law).** The mean of w_k is δ·P_k(α). So the harmonics of degree k have mean Laplacian frequency
F_k = δ(1 − P_k(α)), on every uniform polytope, whatever its symmetry.
- Proof: tr(A M_k) is the sum of P_k(⟨x, y⟩) over the ordered edges, |X|·δ·P_k(α).

**H2 (the spread law).** The variance of w_k is

    V_k = δ² Σ_{m=1..k} a_{k,m}(α) μ_m.

- **The vertex figure.** At a corner x, write each neighbour as y_i = αx + βz_i, with β = √(1 − α²) and z_i a unit vector
  orthogonal to x.
- **Its moments.** μ_m = δ⁻² Σ_{i,j} P_m^{(d−1)}(⟨z_i, z_j⟩) ≥ 0. This is zero exactly when the vertex figure's m-th moment vanishes;
  P_m^{(d−1)} is the Gegenbauer polynomial of the (d−2)-sphere orthogonal to x (Chebyshev T_m when d = 3).
- **Gegenbauer's addition formula.** P_k^{(d)}(α² + β²t) = Σ_{m=0..k} a_{k,m}(α) P_m^{(d−1)}(t), with every a_{k,m} ≥ 0 and
  a_{k,0} = P_k(α)².
- Proof: the second moment of w_k is tr(A² M_k)/|X|. That is the average over corners of Σ_{y,y′ adjacent to x} P_k(⟨y, y′⟩), and
  ⟨y_i, y_j⟩ = α² + β²⟨z_i, z_j⟩.
- So **the spread of degree k is set by the vertex figure alone**: how far it is from a spherical design.

**H3 (exact rungs from designs).** Suppose the vertex figure is a spherical t-design in x^⊥ (μ_1 = … = μ_t = 0). Then for every
k ≤ t, every degree-k harmonic restricted to the corners is an eigenvector with Laplacian eigenvalue exactly F_k.
- Conversely, if the degree-k harmonics are exact, then μ_m = 0 for every m ≤ k with a_{k,m}(α) ≠ 0.
- a_{k,m}(α) is a positive multiple of β^{2m} P_{k−m}^{(d+2m)}(α)², so it vanishes only at special angles.
- Example: the 600-cell's vertex figure is an icosahedron, a 5-design, which gives the look above.

**H4 (design strength from the stabilizer).** The vertex figure is a union of orbits of S = W_J ⋊ H_R, the stabilizer of x₀,
acting on x₀^⊥. Here J is the set of unringed nodes and H_R the diagram symmetries that keep the ringed set R.
- Its m-th moment vanishes whenever S has no nonzero invariant harmonic of degree m on x₀^⊥.
- So its design strength t_v satisfies:
  - t_v ≥ 1 exactly when the moments' sum Σz_i is 0, which by the one-orbit rule happens exactly for the one-orbit shapes;
  - t_v ≥ 2 whenever S acts irreducibly on x₀^⊥, since the only invariant quadratic is then |z|². That happens exactly when
    |R| = 1 and H_R permutes the connected components of J transitively;
  - for |R| = 1 and J connected, t_v ≥ d₂(W_J) − 1, where d₂ is the second-smallest degree of W_J.

**H5 (multiplicity-free shapes; classical).** If the corners are multiplicity-free under W ⋊ H_R (a Gelfand pair), then:
- the Laplacian acts by a scalar on each irreducible piece;
- every polynomial layer is a sum of pieces of eigenspaces;
- the frequency of each representation is a single number.

**Corollary (λ₂ bound).** For every uniform polytope, λ₂ ≤ F₁ = δ(1 − α), with equality exactly when the coordinates are
eigenvectors.
- This is because the coordinate functions are orthogonal to the constants and their average Rayleigh quotient is F₁ (H1 with
  k = 1).

## What will be computed

**Shapes.** All 373 catalogue shapes: uniform, unit weights, with the coordinates and edges built as in stage 1.

**For each shape:**
- δ, α and d.
- The vertex figure at every corner. Its moments must agree from corner to corner.
- μ_m for m = 1 to 14, and t_v, the largest t with μ_1, …, μ_t all below 10⁻¹².
- For k = 1 to 14:
  - F_k;
  - V_k by H2, with a_{k,m}(α) found by solving at k + 1 Chebyshev nodes;
  - σ_k = √V_k.
- For k = 1 to 8:
  - the graph-side first moment, (1/|X|)·Σ over ordered edges of P_k(⟨x, y⟩);
  - the graph-side second moment, (1/|X|)·Σ_x Σ_{y,y′ adjacent to x} P_k(⟨y, y′⟩).
- For shapes with at most 1,000 corners: the eigendecomposition of A and w_k itself, k ≤ 8.
- **Exactness for k ≤ 8.** Zonal harmonics f_u(x) = P_k(⟨x, u⟩) at five random unit centres u. The residual is
  ‖A f_u − δP_k(α) f_u‖ / (δ‖f_u‖).
- **The stabilizer S.**
  - |R|;
  - the components of J and whether H_R permutes them transitively;
  - the type and d₂ of W_J when J is connected.
- **For the complete ladders.**
  - S's orbits on X, from the simple reflections s_j (j ∈ J) and H_R as permutations.
  - The orbital matrices B_i (B_i(x, y) = 1 when g_x⁻¹y lies in orbit i, with g_xx₀ = x).
  - Commutativity, tested by two random combinations.

**From stored data.**
- Stage 1: λ₂, rung frequencies and profiles, layer dimensions, the complete ladders.
- Stage 6: for each shape and representation, the lowest copy layer b and the lowest frequency λ_min.

## Predictions

**V0 (λ₂ bound, against stage 1's λ₂).**
- For all 373 shapes, λ₂ ≤ δ(1 − α), allowing a relative excess of 10⁻⁹.
- Equality, to a relative 10⁻⁸, in exactly the 92 one-orbit shapes.

**V1 (control: the mean law, spectrally).** For every shape with at most 1,000 corners and every k ≤ 8:
- the weights w_k are nonnegative, allowing −10⁻¹⁰;
- they sum to 1;
- their mean is δP_k(α), to a relative 10⁻⁹.

**V2 (control: the spread law).**
- For every shape and every k ≤ 8, the graph-side variance equals δ² Σ a_{k,m}(α) μ_m from one corner's vertex figure, to
  10⁻⁸·δ².
- For shapes with at most 1,000 corners, the variance of w_k agrees too.
- Every a_{k,m}(α) ≥ −10⁻¹⁰ and every μ_m ≥ −10⁻¹², as positive definiteness requires.

**V3 (exact rungs exactly where the vertex figure is a design).**
- (a) For every shape and every k ≤ 8: the degree-k zonal harmonics are exact (residual below 10⁻⁹ at all five centres) if and
  only if μ_1, …, μ_k all vanish. Predicted with no exceptions in the catalogue: no special angle makes a non-design exact.
- (b) For every shape and every k ≤ min(t_v, 8, stage 1's highest layer): stage 1's eigenspaces at frequency F_k hold all of layer k.
  That is, Σ over those rungs of multiplicity × profile[k] equals the dimension of layer k, to 10⁻⁶.

**V4 (design strength of the vertex figure).**
- (a) t_v = 0 in exactly the 281 shapes whose ringed nodes form more than one orbit under the ring-preserving diagram symmetries.
  t_v ≥ 1 in the other 92.
- (b) Among the 92, t_v ≥ 2 exactly when S acts irreducibly on x₀^⊥, that is, when |R| = 1 and H_R is transitive on the
  components of J. No accidental 2-designs.
- (c) For every shape with |R| = 1 and J connected, t_v ≥ d₂(W_J) − 1.

**V5 (complete ladders are Gelfand pairs).** Every one of stage 1's 46 complete ladders has a commutative orbital algebra under
W ⋊ H_R. Commutativity is tested on two random combinations, to a relative 10⁻¹⁰.

**V6 (the bands explain the inversions).**
- Scope: stage 6's 266 shapes, and every pair of representations (ρ, ρ′) present with lowest copy layers b < b′ ≤ 14.
- A pair is **separated** if F_{b′} − 2σ_{b′} > F_b + 2σ_b.
- A pair is **inverted** if λ_min(ρ) > λ_min(ρ′), allowing a relative 10⁻⁹.
- (a) At most 1% of separated pairs are inverted.
- (b) At least 90% of inverted pairs are not separated.

## Read, not predicted

- **The closed-form spectra.** Shapes where H3 fixes several rungs, compared with stage 1's frequencies (the 600-cell, 24-cell,
  4_21, 2_21, 3_21, icosahedron and others).
- **How far F_k is increasing in k.** Per shape, up to its top layer.
- **Separation and τ.** Per shape, the smallest ratio (F_{k+1} − F_k)/(σ_k + σ_{k+1}) over its layers, against stage 6's τ
  (Spearman).
- **Literature.** H1 to H4 rest on Funk–Hecke and Gegenbauer's addition theorem, and may be known in some form, in the theory of
  spherical designs and association schemes. A search will be reported before anything is claimed as new.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
