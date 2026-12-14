# Winter's Question 3.20 in dimensions 3 and 4: predictions before any code

2026-12-14. Michael: "Agree, go". This is option 1: answer Question 3.20 for every irreducible convex uniform polytope of dimension
at most 4. These predictions are written before scripts/certify_snubs.py exists.

## The case list (read in the sources today)

**Winter's question** (thesis, p. 83): "If P is an 'irreducible' uniform polytope (or a Wythoffian polytope), then is it
combinatorially equivalent to a theta_2-spectral polytope?" The text before it explains "irreducible": uniform polytopes whose
symmetry group is not irreducible, such as most prisms and antiprisms, can fail to be spectral.

**Classification** (local Wikipedia 2026-08, "Uniform 4-polytope"):
- Conway and Guy (1965) listed the convex uniform 4-polytopes, and Möller (2004) proved the list complete.
- There are 47 non-prismatic ones. 45 are Wythoffian, of the irreducible groups A4, B4, D4, F4, H4. The other two are the snub
  24-cell and the grand antiprism.
- The prismatic ones are the prisms over convex uniform polyhedra, the duoprisms {p} x {q}, and the antiprismatic prisms.

**The case list.**
- In dimension 3 (classical, not re-read today): the Platonic and Archimedean solids, all Wythoffian except the snub cube and the
  snub dodecahedron. The prisms and antiprisms have reducible symmetry, except the cube and the octahedron, which are Wythoffian.
- In dimension 4: the 45 Wythoffian polytopes, the snub 24-cell, the grand antiprism, and the prismatic forms. Of the prismatic
  forms, only the duoprisms {p} x {p} have an irreducible symmetry group, because the swap of the two factors acts.
- In dimension 2, the regular polygons are Wythoffian.

**What already covers which.**
- Theorem A covers every Wythoffian polytope of an irreducible group.
- Proposition C(a) covers the grand antiprism, exactly.

What remains: the {p} x {p} duoprisms, the snub cube, the snub dodecahedron and the snub 24-cell.

## Checks, with the expected result

- **U2 (duoprisms).** The graph of {p} x {p} is the product of two p-cycles. Its Laplacian eigenvalues are
  (2 - 2cos(2 pi a/p)) + (2 - 2cos(2 pi b/p)). So lambda_2 = 2 - 2cos(2 pi/p), with multiplicity exactly 4, and the eigenspace
  consists of the coordinate functions of the standard {p} x {p}. That makes it theta_2-spectral as it stands. Confirmed
  numerically for p = 3..20.
- **S1 (snub cube).** The group is B3+, with simple roots e1-e2, e2-e3, e3. The uniform point is p_u = (t, 1, 1/t), where t is the
  tribonacci constant (t^3 = t^2 + t + 1). The checks:
  - (a) in Q(t), exactly: the three edge types of G+ have the same length, and the hull is certified with edges G+ and f-vector
    (24, 60, 38): 6 squares and 32 triangles;
  - (b) T is a rational 3 x 3 matrix, theta_2 its largest root, and X_theta = rho(w) p satisfies A X_theta = theta_2 X_theta,
    with rank 3;
  - (c) exact inertia gives multiplicity exactly 3, and theta_2 is the second largest eigenvalue;
  - (d) the hull of X_theta is certified exactly, with edges G+ and the same faces as the uniform snub cube under the group
    labelling.
- **S2 (snub dodecahedron).** The group is H3+ in the frame of the icosahedron (0, +-1, +-phi). The uniform point p is the
  article's, where xi is the real root of x^3 + 2x^2 - phi^2, so xi has degree 6 over Q. The simple system is the one whose
  chamber contains p. The checks:
  - (a) as S1, in Q(xi): f-vector (60, 150, 92), with 12 pentagons and 80 triangles;
  - (b) T is a 3 x 3 matrix over Q(sqrt5), and theta_2 lies in a field of degree at most 6;
  - (c) and (d) as S1.
- **S3 (snub 24-cell).** The group is D4+, with simple roots e1-e2, e2-e3, e3-e4, e3+e4. The uniform point is
  p_u = (phi, 1, 1/phi, 0)/2, so p_u lies in Q(sqrt5), and its orbit is the 600-cell minus a 24-cell. The checks:
  - (a) uniform edges and a certified hull with edges G+ (432) and f-vector (96, 432, 480, 144): 24 icosahedra and
    120 tetrahedra;
  - (b), (c) and (d) as S1, with multiplicity exactly 4.

If U2 and S1-S3 hold, then together with Theorem A, Proposition C(a) and the classification: every irreducible convex uniform
polytope of dimension at most 4 is combinatorially equivalent to a theta_2-spectral polytope. That is a complete answer to
Question 3.20 in these dimensions, computer-assisted with exact arithmetic for the three snubs and the grand antiprism.

## Read, not predicted

- theta_2 and its minimal polynomial for each snub.
- Whether a uniform snub is itself theta_2-spectral, that is, whether p_u is a multiple of the eigenvector p.
- The running time.
