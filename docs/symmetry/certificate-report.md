# An exact certificate for the grand antiprism (Winter's Question 3.19): report

2026-12-13.
- Predictions: docs/symmetry/certificate-predictions.md, commit ff001a5, before any code.
- Data: data/symmetry/certificate_ga.json, and certificate_ga_firstrun.json (see "One slip").
- Script: scripts/certify_ga.py. It runs in about 7 seconds and needs only Python's Fraction and Decimal, plus numpy and scipy
  to propose candidate facets.

## Result

| | Check | Result |
|---|---|---|
| C1 | the shape: 600-cell exactly, two decagons removed, 100 vertices, 500 edges, degree 10 | held |
| C2 | span(X1, A X1) is A-invariant exactly; theta_2 = (b + sqrt Delta)/2; A X_theta = theta_2 X_theta, rank 4 | held |
| C3 | exact inertia: 5 eigenvalues above 8.2285, 1 above 8.2286, so theta_2 has multiplicity exactly 4 | held |
| C4 | hull of the theta_2-realization: 320 facets verified exactly, closed; f-vector (100, 500, 720, 320); edges = G | held |
| C5 | the same for the standard grand antiprism; same facet vertex sets (300 tetrahedra, 20 pentagonal antiprisms) | held |
| C6 | Izmestiev's edge entries, exact squares in K: two values (200 and 300 edges), ratio 1.569 +- 0.001 | held |

The exact values (read, not predicted):
- In the basis X1, X2 = A X1 the adjacency matrix acts by A X2 = a X1 + b X2, with
  - a = -3/2 - (5/2) sqrt5;
  - b = 7/2 + (5/2) sqrt5;
  - Delta = b^2 + 4a = 75/2 + (15/2) sqrt5. Its norm is 1125 = 5 x 15^2, not a rational square, so Delta is not a square in
    Q(sqrt5).
- theta_2 = (b + sqrt Delta)/2 = 8.228511020788 is a root of t^4 - 7t^3 - 16t^2 + 52t - 29. As a Laplacian eigenvalue it is
  10 - theta_2 = 1.771489.
- The two edge entries of H are 1.1716e-4 (on 200 edges) and 1.8385e-4 (on 300 edges), in the ratio
  1.569170538519217732523648223.
- The floating-point implementation of beyond_data.py agrees with the exact entries to 2.2e-15.

## One slip

The first run reported the ratio as 1.569449. The cause was in reporting, not in any decision: it converted each exact value to a
float coefficient by coefficient, and the terms cancel, so about four digits were lost. The cross-check against floating point
flagged it at 2.7e-4.

All checks held in that run too. The prediction's tolerance of 0.001 covers both values, and no decision used floating point. The
values are now evaluated to 60 digits (Decimal), and the cross-check agrees to 2.2e-15. The first run's output is kept as
certificate_ga_firstrun.json.

## What it means

Every step is now exact:
- the theta_2-eigenspace of the grand antiprism's graph has dimension exactly 4;
- the realization by that eigenspace is a convex polytope with the same facets as the grand antiprism, so it is theta_2-spectral
  and combinatorially equivalent to it;
- its Izmestiev matrix has two different edge entries.

By the note's Lemmas 6.1 and 6.2, no affine image of it meets Winter's Theorem 3.14 criterion, so Question 3.19 has a negative
answer. This is a computer-assisted proof with exact arithmetic. It also settles, for the grand antiprism, the face-lattice
question the note had left open: the answer to the other half of Question 3.20 is yes for this non-Wythoffian uniform polytope.

The A4+, B4+ and F4+ examples stay numerical.

## Why each step is a proof

- **Arithmetic.** Elements of Q(sqrt5) and K = Q(sqrt5)(sqrt Delta) are tuples of exact fractions. The representation is unique
  because Delta is not a square in Q(sqrt5). Signs are decided by comparing squares: a + b sqrt5 with a^2 against 5 b^2, then
  p + q sqrt Delta with p^2 against q^2 Delta.
- **Multiplicity.** By Jacobi's rule, the number of negative eigenvalues of q A - p I equals the number of sign changes in the
  sequence of its leading principal minors. These are computed exactly by fraction-free elimination, and none was zero.
- **Facets.** Each facet is a hyperplane <n, x> = 1 through 4 linearly independent vertices, with every other vertex strictly
  inside. That makes it a facet.
- **Completeness.** Each facet's 2-faces close up: every side of every 2-face lies in exactly two of the facet's 2-faces, and
  Euler's formula holds. So every 2-face of every listed facet was found, and so was the facet beyond it. Because the
  facet-ridge graph of a polytope is connected, no facet is missing.
- **Edges.** Edges are the sides of 2-faces, found by exact side-of-line tests in a coordinate plane onto which the 2-face
  projects injectively.
- **Izmestiev's entries.** For each edge, the facets around it are ordered by their shared 2-faces. Their normals are the polar
  polygon's vertices. The polygon's squared area is the squared norm of a bivector, and |x_u ^ x_v|^2 is a polynomial in the
  coordinates, so the squared entry lies in K.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/certify_ga.py   # about 7 seconds
