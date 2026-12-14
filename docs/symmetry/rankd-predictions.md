# The closed form of Izmestiev's matrix in every rank: predictions before the checking code

2026-12-14. This is item 2 of the plan Michael agreed to ("Agree, go"). It is written before scripts/rankd_checks.py exists.

## The claim and its proof (derived before the checks)

Let W be irreducible of rank d >= 4, p a point of the open chamber, and Q = conv(W+ p). Assume the cell structure:
- the facets are the images of the simplex Delta = conv(s_1 p, ..., s_d p) under odd elements, and the images of the big cells
  C_k = conv(W+_{[d] - k} p);
- the edges are G+;
- the facets around an edge of type ij are the big cells C_k for the d - 2 nodes k outside {i, j}, together with one simplex if
  m_ij >= 3 and two if m_ij = 2.

The rank-5 look (A5+, B5+, 3 points each, 10 = 2d facets at a corner) agreed with this.

Then, with a_k = <p, n_k> and b_k = <p, omega_k>:

    T_ij = 2^(d-1)/(d-2)! * prod_{k not in {i,j}} (a_k/b_k) / |det(s_1 p, ..., s_d p)|.

The proof is that of the rank-4 case:
- Let e_m = s_m p and let sigma be the dual basis. The polar points are y_Delta = sum sigma_m and
  y_k = omega_k/b_k = y_Delta - (2a_k/b_k) sigma_k.
- The polar face of the edge e_i e_j is the (d-2)-simplex (y_Delta, y_k : k not in {i,j}) when m_ij >= 3. When m_ij = 2 it is
  two copies of that simplex, swapped by r_ij. A corner has 2 edges of the first kind and 1 of the second, so in both cases
  T_ij = 2 vol_{d-2}(simplex) / |e_i ^ e_j|.
- The volume is (1/(d-2)!) |wedge over k of (2a_k/b_k) sigma_k|.
- Jacobi's identity gives |wedge over k not in {i,j} of sigma_k| = |e_i ^ e_j| / |det e|.

For d = 4 this is the note's Proposition 6.3. The formula is again proportional to x_i x_j with x_i = b_i/a_i.

**Corollary (explicit weights).** Set c_ij = T_ij / nu_ij, proportional to x_i x_j / nu_ij. Izmestiev's matrix of Q is then
proportional to mu I - L_c. By Section 4's argument, lambda_2(L_c) has multiplicity exactly d, and its eigenspace is the
coordinates of Q. So every such Q is the slowest drawing of G+ for explicit weights. This gives a (d-1)-parameter family of
weightings, out of the C(d,2) - 1 dimensional space of all weightings, on which lambda_2 is provably equivariant. Bottleneck
failures can only occur off this family.

The plain weights c = 1 lie in the family exactly when nu_ij is proportional to x_i x_j for some positive x. For a path diagram
with an end node, such as A4, they do not. For D4, they do: x is the same on the three leaves and twice as large at the centre.

## Checks, with the expected result

- G1 (the formula, ranks 4-6, floating point). For A4, B4, D4, F4, A5, B5, D5, A6, B6, D6 and E6, at 4 random chamber points each
  (seeded):
  - Izmestiev's per-corner totals at the identity, computed by the vertex-local method of scripts/izmestiev_high.py, agree with the
    formula to relative 1e-8, as absolute values;
  - the corner has exactly 2d facets;
  - the neighbours r_ij^(+-1) are exactly the extreme rays of the tangent cone, computed among the 400 nearest vertices (a
    floating-point check of (E)).
- G2 (the corollary, floating point). For A4, B4, F4, A5 and D5, at 2 random points each, the weighted Laplacian with
  c_ij = T_ij/nu_ij has lambda_2 of multiplicity d, its eigenspace is the coordinates of Q (residual below 1e-8), and the gap to the
  next eigenvalue is positive. These are computed on the whole graph with sparse eigensolvers.
- G3 (D4's plain weights are in the family). At D4's theta_2-drawing, c = 1 is proportional to x_i x_j / nu_ij. Equivalently,
  Izmestiev's per-edge entries of the D4+ theta_2-drawing are all equal, to 1e-9.
- G4 (control: d = 3 is different). For B3+ and H3+, the formula with d = 3 holds for the edge types with m_ij >= 3 and fails, by
  more than 5%, for the type with m_ij = 2. There the "big cell" is the edge itself, so the cell structure assumed above is wrong.

## Read, not predicted

- The facet counts at a corner, and their sizes.
- The constant's size.
- Run times.
