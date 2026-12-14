# The face structure of generic rotation-orbit polytopes, (E) and (H) proved: predictions before the checking code

2026-12-14. Michael: "Go on both" (item 3: the cell-structure hypotheses on the whole chamber; item 4: publication). While
planning the chamber scan I found a proof. It is written here before scripts/structure_checks.py exists, and the scan below tests
it.

## The theorem

Let W be a finite irreducible reflection group of rank d >= 2, p a point of the open chamber, and Q = conv(W+ p). Let:
- a_k = <p, n_k> and b_k = <p, omega_k>;
- v = sum_k omega_k / a_k, so that <n_k, v> = 1/a_k;
- S = <p, v> = sum_k b_k / a_k.

**(i) Key inequality.** For every w in W other than 1, <p - w p, v> >= 2, with equality exactly when w is a simple reflection.

Proof. Write w = s_{i_1} ... s_{i_l} as a reduced word. Then p - w p = sum_t 2 a_{i_t} beta_t, where
beta_t = s_{i_1} ... s_{i_(t-1)} n_{i_t} is a positive root. The term t = 1 contributes 2 a_{i_1} <n_{i_1}, v> = 2, and every
other term is positive, because positive roots have nonnegative coefficients in the n_k and <n_k, v> > 0.

**(ii) Two families of facets.**
- The simplex Delta_m = conv(s_m s_n p : n = 1..d) is a facet of Q through p. It has normal s_m v and lies in the hyperplane
  <x, s_m v> = S - 2. The vertex set is exact by (i), and the d points are affinely independent.
- C_k = conv(W+_{[d]-k} p) lies in the supporting hyperplane <x, omega_k> = b_k, and touches it exactly in W_{[d]-k} p.

**(iii) The tangent cone at p is**

    K_p = {x : <x, omega_k> <= 0 for all k,  <x, s_m v> <= 0 for all m}.

Write x in the basis n, with coordinates z_k = <x, omega_k>, and put u = -z. Then K_p becomes
{u >= 0 : (C u)_m <= (a_m/2) sum_k u_k/a_k for all m}, with C the Gram matrix. Its cross-section with sum u/a = 2 is the
polytope {u >= 0 : sum u_k/a_k = 2, C u <= a}. Its vertices:
- A constraint (C u)_m <= a_m can be tight only if m is in the support of u, since off the support (C u)_m <= 0.
- A tight m has u_m = a_m + sum_k |C_mk| u_k >= a_m, so u_m/a_m >= 1.
- A vertex with support of size s needs s - 1 tight constraints. For s >= 3 the sum u/a would then exceed 2, which is
  impossible. For s = 1 the single constraint is violated.
- So every vertex has support {i, j}, and these are exactly the directions r_ij p - p and r_ij^-1 p - p. They coincide when
  m_ij = 2.

Every w p - p lies in K_p by (i) and dominance, and the extreme rays of K_p are realized by vertices, so K_p is the tangent cone.
Hence:
- **(E)** The edges at p are exactly r_ij^(+-1) p, for every p in the open chamber.
- **(H) and the cell structure.** The facets through p are the d simplices Delta_m, together with the C_k that are
  (d - 1)-dimensional. That is all of them when d >= 4. When d = 3 it is those whose pair {i, j} = [3] - {k} has m_ij >= 3. The
  facets' vertex sets do not depend on p, so the combinatorial type is constant on the open chamber.

## Checks, with the expected result

- **P1 (exact).** At 3 random rational points each for B3, A4 (in the hyperplane coordinates), B4, D4, F4 and B5, the key
  inequality (i) holds over all of W, with equality exactly at the d simple reflections. Exact rational arithmetic; W has 48, 120,
  384, 192, 1152 and 3840 elements.
- **P2 (scan, floating point, including near the walls).** For A3, B3, H3, A4, B4, D4, F4, A5, B5 and D5:
  - 30 points each: 10 well inside the chamber; 10 with one a_k a thousand times smaller than the others; 10 with two such a_k.
  - At each point, the edges at p (the extreme rays of the tangent cone of the whole orbit, for groups of up to 1,920
    vertices) are exactly r_ij^(+-1) p.
  - The number of facets through p is 2d for d >= 4, and 3 + #{pairs with m_ij >= 3} for d = 3.
  - Their normals are the omega_k and the s_m v.
- **P3 (consequence).** Proposition 6.3's polar-face assumption then holds at every point. At 5 points per group with
  a_k / a_max down to 1e-3, the formula matches the vertex-local Izmestiev totals to relative 1e-8.

## Read, not predicted

- How close to the walls floating point still resolves the structure.
- Whether this is in the literature (part of item 4's search).

## Amendment 1 (written after the first run, before the rerun)

- What the first run gave: P1 held for all six groups. P2 held at all 30 points for A3, H3, A4, D4, F4 and A5. It FAILED at 2 of
  the 10 two-small points for both B3 and B4, where the edge test found one extra extreme ray. It then crashed for B5, where Qhull
  raised a precision error on the full 5D hull at a near-wall point. P3 was not reached.
- The cause: the edge test took the hull of the cross-section points (x - p)/<x - p, -p>. That cross-section scales a short edge
  of length eps by 1/eps^2. With two a_k at 1e-3, the points span six orders of magnitude, and Qhull reports a spurious vertex.
  A look (unregistered) tested 40 two-small points each of B3 and B4 by linear programming on the unit directions
  (x - p)/|x - p|. A direction is extreme iff it is not a nonnegative combination of the others. The LP agreed with the theorem
  at all 80 points, while Qhull disagreed at 9 and 3.
- The rerun of P2 uses that LP edge test. For the facets through p it uses the hull of {0} together with the extreme unit
  directions only (at most 2 C(d,2) well-scaled vectors). The cone's facets are those through 0, and their normals are matched to
  the omega_k and the s_m v. P1 and P3 are unchanged. The first run is kept in data/symmetry/structure_checks_firstrun.json.
