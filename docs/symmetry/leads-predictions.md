# The two leads: predictions before the checking code

2026-12-14. Michael: "the two leads." Both came out of looking back at stored data the same day.
- **Lead A, the −1.** The quotient matrix T of the snub cube and of the snub dodecahedron has the eigenvalue −1
  (data/symmetry/snubs_checks.json). A numerical look found the same for the icosahedron, which is the snub tetrahedron.
- **Lead B, the factor 2.** T of the snub 24-cell has the factor t^2 - 4t - 24. That is the snub cube's factor t^2 - 2t - 6 with
  t replaced by t/2 (up to a constant), so θ₂ = 2 + 2√7 = 2(1 + √7).

While planning the checks I found a derivation that explains both. It is written here before scripts/leads_checks.py exists, and
the checks below test it.

## Setting

- **T.** As in the note, T is the sum of the snub graph's neighbour maps at a vertex: each rotation r_ij = s_i s_j of order
  m_ij >= 3 together with its inverse, and each half-turn (m_ij = 2) once. T acts on R^d. If Tv = θv, the field w x_0 -> w v is an
  eigenvector of the snub graph with eigenvalue θ. By Proposition E, θ₂ is T's largest eigenvalue in the cases below.
- **Star diagram.** A center c joined to k leaves, with cosines A_l = cos(π/m_cl), m_cl >= 3. The leaves commute with each other.
  Write S = sum A_l^2, D = 1 - S (the determinant of the Gram matrix C of the unit normals), and w = sum A_l n_l.
- **The finite stars:**
  - k = 1: the dihedral groups I2(m), whose snub is the m-gon;
  - k = 2: every irreducible rank-3 group (A3, B3, H3), with the middle node as center;
  - k = 3: D4 alone.

## The theorem

Let λ_k = (k^2 - k - 4)/2.

**(i)** For every leaf l:
- T n_l = λ_k n_l + 4(k - 1) A_l n_c + 4 A_l w;
- T n_c = (C(k,2) + 4S - 2k) n_c + 2(k - 1) w.

**(ii) The −1.** The (k - 1)-dimensional space {sum x_l n_l : sum x_l A_l = 0} is an eigenspace of T with eigenvalue λ_k,
whatever the cosines are.
- For k = 2 that is −1, with eigenvector A_2 n_1 - A_1 n_2 (Lead A).
- For D4 (k = 3) it is 1, twice.

**(iii) The plane.** The plane span{n_c, ω_c} is T-invariant. In the basis (n_c, ω_c), T acts on it by

    M(k, D) = [[C(k,2) - 4k + 6 - 4D,  -4(k - 1)],
               [2(k - 1) D,            2k + C(k,2) - 4D]],

and M(k, D) = (k - 1) M(2, D) + (k - 2)((k - 5)/2 + 4D) I.

**(iv) Closed forms.** For k = 2 the plane's eigenvalues are 2 - 4D ± √(9 - 8D). So θ₂ depends only on the Gram determinant:
- θ₂ = √5 for the icosahedron (D = 1/2);
- θ₂ = 1 + √7 for the snub cube (D = 1/4);
- θ₂ = φ + √(6 + √5) for the snub dodecahedron (D = 1/(4φ^2)).

In general θ(k, D) = (k - 1) θ(2, D) + (k - 2)((k - 5)/2 + 4D).

**(v) Folding.** Merging two orthogonal leaves with cosines a and b into the leaf (n_i + n_j)/√2 gives the cosine √(a^2 + b^2).
So S and D do not change. Folding D4 gives B3 (two leaves merged) and G2 (all three merged), and all three have D = 1/4.

**(vi) Lead B.** For k = 3 and D = 1/4 the shift (k - 2)((k - 5)/2 + 4D) is 0. So T of D4 on the plane is exactly twice T of B3
on the plane: θ(snub 24-cell) = 2 θ(snub cube), and the conjugates double too.
- The factor 2 is k - 1.
- Folding explains why D is the same, not where the factor comes from.
- The shift vanishes only because D = 1/4.

**Proof (outline).** Use s_j x = x - 2<x, n_j> n_j, <n_c, n_l> = -A_l, and <n_i, n_j> = 0 for leaves i != j. The terms of T
acting on a leaf vector n_l are:
- the center pair with l: (4A_l^2 - 2) n_l;
- each center pair with another leaf j: 2 n_l + 4A_l n_c + 4A_l A_j n_j;
- each leaf pair containing l (once): -n_l;
- each other leaf pair: n_l.

Their sum is (i). For T n_c: each center pair gives (4A_j^2 - 2) n_c, and each leaf pair gives n_c + 2A_i n_i + 2A_j n_j.
(ii) follows from (i) by linearity. (iii) follows from (i) with u = n_c + w = D ω_c.

## Checks, with the expected results

**A. Exact algebra, every cosine a symbol** (exact polynomials over Q, in the coordinates of the root basis).
- **A1.** For k = 1 to 5 with symbols A_1..A_k:
  - T e_l and T e_c are as in (i), as polynomial identities;
  - T u = (2k + C(k,2) - 4D) u - 4(k - 1) D e_c with u = e_c + w;
  - det(tI - T) = (t - λ_k)^(k-1) (t^2 - τ t + δ), with τ and δ the trace and determinant of M(k, D);
  - the identity in (iii) holds.

  For k >= 4 the diagram is not finite, but the identities are algebraic.
- **A2.** For k = 2: (T + I)(A_2 e_1 - A_1 e_2) = 0, and det(tI - T) = (t + 1)(t^2 - (4 - 8D) t + 16D^2 - 8D - 5).

**B. Exact values against stored data.** I have already seen these numbers (they started the leads), so B tests the formula, not
new data.
- **B1.** The closed forms give the stored minimal polynomials:
  - t^2 - 5 for the icosahedron (stop 20 stored λ₂ = 5 - √5);
  - t^2 - 2t - 6 for the snub cube;
  - t^4 - 2t^3 - 13t^2 + 4t + 19 for the snub dodecahedron (the quadratic over Q(√5) times its conjugate);
  - t^2 - 4t - 24 for the snub 24-cell.
- **B2.** D(D4) = D(B3) = D(G2) = 1/4 exactly. The stored characteristic polynomials of T equal (t - λ_k)^(k-1) times the plane's
  factor for the snub cube, the snub dodecahedron (over Q(√5)) and the snub 24-cell.

**C. The actual graphs** (floating point). Build each snub graph as the Cayley graph of W+ with the neighbour maps above:
icosahedron 12 vertices, snub cube 24, snub dodecahedron 60, snub 24-cell 96.
- **C1.** In the full adjacency spectrum, θ₂ equals the closed form, with multiplicity exactly d (3, 3, 3, 4).
- **C2.** The fields w -> w v are eigenvectors of the adjacency matrix:
  - with v in the eigenspace of (ii), eigenvalue λ_k (−1, −1, −1, 1);
  - with v the θ₂-vector of the plane, eigenvalue θ₂.

  Relative residual below 1e-9.
- **C3.** For the snub 24-cell, the θ₂-vector lies in the triality-fixed plane span{n2, n1 + n3 + n4}.
- **C4.** The −1 drawing of the icosahedron (w -> w v) is an octahedron: 6 distinct points, each hit twice. Derivation: v is
  proportional to n1 - n3 = (e1 - e2 - e3 + e4)/√2 in A3's coordinates, and its orbit under the even permutations is the six vectors
  ±(e_i + e_j - e_k - e_l).

**D. Controls that can fail.**
- **D1 (antiprisms).** For I2(n) x A1 (the n-gonal antiprism) one of the two non-commuting pairs becomes a half-turn, counted once,
  so the theorem does not apply. Expected: T has the eigenvalues 0 and 2cos(2π/n) ± 2cos(π/n), so −1 is an eigenvalue of T only
  for n = 5 (n = 3 to 12).
- **D2 (folding alone).** Folding paths changes D: A5 -> C3 (3/16 -> 1/4) and E6 -> F4 (3/64 -> 1/16). Expected: the largest
  eigenvalue of T is not proportional across the fold. The ratios for A5/B3 and E6/F4 are not within 1e-9 of any p/q with q <= 12,
  while D4/B3 is exactly 2.
- **D3 (the shift).** Twenty random real stars (Tits representation, cosines in (0.1, 0.9)), each k = 3 star paired with a k = 2
  star of the same D. Expected: θ(3) - 2 θ(2) = 4D - 1 to 1e-9 for both roots of the plane. So the factor 2 fails whenever D is not
  1/4.

## Read, not predicted

- The −1 drawings of the snub cube and the snub dodecahedron (number of distinct points, edge lengths).
- Whether the path diagrams A4, B4, F4, H4 (not stars) show anything like (ii).
