# Stop 20: global analysis, analysis on manifolds. Predictions

Written 2026-12-10 before any stop-20 code existed. Expected numbers: data/expected/stop-20.json. From memory
and hand reasoning. While planning I read the earlier stops' tables (names, sizes, the census of stop 12,
the characters and Molien series of stop 13); nothing of stop 20 had been computed.

Analysis done on whole manifolds: the Laplace operator and its spectrum, harmonic forms, critical points
of functions (Morse theory, also on spaces of paths), fixed points of maps, and singular points of
functions. Every piece is carried by a shape or manifold the atlas already holds.

## What will be built

1. Hodge theory on cell complexes. For stop 12's 42 three-manifolds (quotients of the 600-cell), its 11
   surfaces and its 7 products of spheres: the Laplace operators on k-chains with real coefficients, their
   zero eigenvalues (harmonic chains) and the alternating sum of the heat traces.
2. Spectra of vertex graphs: of the regular polytopes of stop 1, and of the 600-cell's 42 quotients,
   against the character table of the binary icosahedral group (stop 13).
3. The spectrum of the smooth Laplace operator on the same 42 manifolds: the multiplicity of the eigenvalue
   k(k + 2), three ways (characters; direct averaging on polynomials in four variables; stop 13's Molien
   series), the first eigenvalue, which manifolds sound alike, the heat trace and Weyl's law.
4. Morse theory. (a) A height function on each simple polytope of stop 5 that has coordinates: vertices
   counted by their number of descending edges. (b) Geodesics on spheres as critical points of the energy
   of a path: the number of negative directions of the second variation, by finite differences.
5. Fixed points. For the simplicial regular polytopes (simplices, cross-polytopes, polygons, icosahedron,
   600-cell): Lefschetz's number of each symmetry, from the faces it maps to themselves.
6. Singular points of functions. For the simple singularities of stop 18, as plane curves: the critical
   points of the function after a small linear perturbation, complex and real.
7. Angle defects of the 16 three-dimensional shapes of stop 1 and of their duals.

## Predictions

- G1. (a) For each of the 60 complexes the number of zero eigenvalues (below 1e-8) of the Laplace operator on
  k-chains is the k-th Betti number recorded in stops 10 and 12: (1, 0, 0, 1) for all 42 three-manifolds,
  whatever their first homology group (torsion is invisible); (1, 2g, 1) for the orientable surfaces
  (g = 0, 0, 3, 26, 50, 1, 0, 0, 0); (1, 0, 0) for the two projective planes; the products as stop 12 has
  them. (b) The alternating sum over k of the traces of exp(-t Laplace_k) equals the Euler characteristic
  at t = 0.1, 1 and 10, to 1e-8.
- G2. (a) The Laplace spectrum (degree minus adjacency) of the vertex graph: n-simplex: n + 1 (n times);
  n-cube: 2j with multiplicity C(n, j); n-orthoplex: 2n - 2 (n times) and 2n (n - 1 times), each for n = 3
  to 8; icosahedron: 5 - sqrt 5 (3), 6 (5), 5 + sqrt 5 (3); dodecahedron: 3 - sqrt 5 (3), 2 (5), 3 (4),
  5 (4), 3 + sqrt 5 (3); 24-cell: 4 (4), 8 (9), 10 (8), 12 (2); 600-cell: 9 - 3 sqrt 5 (4), 10 - 2 sqrt 5 (9),
  9 (16), 12 (25), 14 (36), 10 + 2 sqrt 5 (9), 15 (16), 9 + 3 sqrt 5 (4); always with 0 once. To 1e-9.
  (b) The 600-cell's nine eigenvalues are 12 (1 - chi(c)/chi(1)) with multiplicity chi(1)^2, chi running over
  the nine characters in stop 13's table and c the class of the 12 neighbours of 1. For each of the 42
  quotients the vertex Laplace operator has the same nine values with multiplicities
  (1/|G|) sum over the rotations (a, b) of the group of chi(a) chi(b). (c) For every one of the 42, the
  multiplicities of the six smallest of these values equal the multiplicities of the six smallest
  eigenvalues k(k + 2), k = 0 to 5, of the smooth Laplace operator of G3.
- G3. On the quotient of the unit 3-sphere by a group G of rotations x -> a x b^-1 the eigenvalue k(k + 2) has
  multiplicity m_k = (1/|G|) sum of U_k(Re a) U_k(Re b), U_k(cos t) = sin((k + 1)t)/sin t. (a) For all 42
  classes and k = 0 to 12 this equals the number found by averaging the group on polynomials of degree k
  in four variables (invariants of degree k minus invariants of degree k - 2). (b) For the 12 classes acting
  on one side, m_k = (k + 1) times stop 13's Molien coefficient, k = 0 to 80. (c) The first eigenvalue above 0
  is k(k + 2) with (k, multiplicity): 3-sphere (1, 4); projective space (2, 9); L(n,1) for n = 3, 4, 5, 6, 10:
  (2, 3); L(5,2), L(10,3), L(12,5), L(15,4), L(20,9), L(30,11): (2, 1); quaternion group (4, 10); binary
  dihedral of order 12 and of order 20: (4, 5); binary tetrahedral (6, 7); binary icosahedral (12, 13):
  eigenvalue 168; quaternion group x Z3 and x Z5: (4, 2); binary dihedral 20 x Z3 and 12 x Z5: (4, 1);
  binary tetrahedral x Z5: (6, 1). (d) Two classes have the same m_k for all k up to 120 exactly when they
  are of the same kind (a class and its mirror image): 23 different spectra (Ikeda). (e) With the
  eigenvalues up to k = 1,000, the heat trace Z(t) = sum of m_k exp(-t k(k + 2)) satisfies
  |G| Z(t) 4 t^(3/2) exp(-t) / sqrt(pi) = 1 to 1e-8 at t = 0.0005 for all 42: the order of the group can be
  heard. (f) The number of eigenvalues up to k = 1,000, times |G|, divided by the 3-sphere's, is within
  0.003 of 1 (Weyl).
- G4. (a) For each simple shape of stop 5 with coordinates (99 shapes, dimensions 2 to 8) and each of 5 random
  directions, the number of vertices with exactly j lower neighbours is the entry h_j of stop 5's
  h-vector, for every j. (b) On the unit n-sphere, n = 2, 3, 4, the geodesic of length L between two points,
  as a path of 60 segments, is a critical point of the energy whose second variation has exactly
  (n - 1) floor(L / pi) negative directions and no zero direction, for L/pi = 0.3, 1.7, 2.3, 3.7, 4.3
  (the five shortest geodesics between two points 0.3 pi apart: indices 0, 1, 2, 3, 4 times n - 1) and for
  L/pi = 0.8, 1.2, 2.8.
- G5. For every symmetry g examined of the n-simplex, n-orthoplex (n = 2 to 8), the regular polygons with
  5 to 12 sides, the icosahedron and the 600-cell (all elements where the group has at most 20,000; 5,000
  random ones otherwise): the alternating sum over the faces that g maps to themselves, each with the sign
  of the permutation of its vertices, equals 1 + (-1)^(n-1) det g, and equals the Euler characteristic of
  the fixed sphere (0 if g fixes no point). For the 600-cell: 7,200 symmetries with 0 and 7,200 with 2; all
  6,061 symmetries without a fixed point are rotations (stop 12's count). Where all elements are examined,
  the number with a fixed space of each dimension is stop 3's count.
- G6. For x^2 + y^(k+1) (k = 1 to 8), x^2 y + y^(k-1) (k = 4 to 8), x^3 + y^4, x^3 + x y^3, x^3 + y^5 and
  x^2 y - y^3, and 20 random rational linear perturbations of each: (a) the perturbed function has exactly
  mu critical points in the complex plane, all non-degenerate, mu being the number of nodes of the
  diagram (stop 18); (b) the sum of the signs of the Hessian determinant over the real critical points
  is the same for all 20: 1, 0, 1, 0, 1, 0, 1, 0 for A1 to A8; 0, -1, 0, -1, 0 for D4 to D8; 0, -1, 0 for E6,
  E7, E8; -2 for x^2 y - y^3.
- G7. For the 16 three-dimensional shapes of stop 1 the angles at each vertex fall short of a full turn by
  4 pi / (number of vertices), and for each of the 16 dual shapes (one vertex per face, stop 1's count)
  the shortfalls add up to 4 pi, to 1e-9.

## Borrowed theorems

Hodge's theorem in Eckmann's finite form; McKean and Singer's heat formula for the Euler characteristic;
the decomposition of functions on a group by characters; harmonic polynomials on the 3-sphere and Ikeda's
theorem on isospectral spherical space forms; Weyl's law; the Morse count behind the h-vector; Morse's index
theorem and Bott's cells of the loop space of a sphere; Hopf's trace formula and Lefschetz's fixed-point
theorem; Milnor's count of critical points and the index formula of Eisenbud, Levine and Khimshiashvili
(index = 1 - number of real branches for a plane curve, after Arnold); Descartes's theorem.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Zero eigenvalues are those below 1e-8.
Tolerances are as stated; no check evaluates a polynomial of degree above 12 in floating point without an
exact counterpart.
