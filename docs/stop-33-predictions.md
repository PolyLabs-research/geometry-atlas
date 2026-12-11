# Stop 33: difference and functional equations. Predictions

Written 2026-12-11 before any stop-33 code existed. Expected numbers: data/expected/stop-33.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it, except where
marked recalled. Nothing of stop 33 had been computed. The earlier tables I join to (stop 1's shapes, stop
20's graph_spectra rows for the five solids, stop 32's polytope_spaces and topology_counts) were read in full.

Equations whose unknown is a sequence or a function: rules that give the next term from the last ones,
and rules a function must obey at all points at once. Each object is defined where it is used.

## What will be built

1. Recurrences on the atlas's shapes: Lucas's numbers, walks on the solids, diagonals of the polygons.
2. Conway and Coxeter's friezes and the triangulations of a polygon.
3. Recurrences that repeat whatever the start; the pentagon recurrence and Rogers's dilogarithm.
4. The pentagram map on polygons.
5. Equations for iteration and for characterising a function: Schroeder, Abel, Chebyshev, the gamma
   function, Cauchy's equation and its stability.
6. Difference calculus: Bernoulli's numbers, Euler and Maclaurin's formula, Stirling's numbers.

## Predictions

- E1. (a) The numbers of open sets of the n-gon spaces of stop 32 (18, 47, 123, 322, 843, 2,207, 5,778, 15,127, 39,603, 103,682 for n = 3 to 12)
  are L(2n) = phi^(2n) + phi^(-2n) = the trace of the 2n-th power of the matrix [[1, 1], [1, 0]], and obey
  a(n+1) = 3 a(n) - a(n-1). (b) Closed walks. On the graph of corners and edges of each of the five
  solids (built from stop 1's coordinates), the number w(t) of walks of t steps from a corner back to
  itself, t = 0 to 12, counted with whole-number powers of the adjacency matrix, equals (1/V) times the
  sum of (d - lambda)^t over stop 20's eigenvalues lambda with their multiplicities (d = edges at a
  corner, V = corners): tetrahedron 1, 0, 3, 6, 21, 60, 183, ...; octahedron 1, 0, 4, 8, 48, 160, 704, ...; cube
  1, 0, 3, 0, 21, 0, 183, ...; icosahedron 1, 0, 5, 10, 65, 260, 1,365, ...; dodecahedron 1, 0, 3, 0, 15, 6, 87, ... for t = 0
  to 6. The shortest linear recurrence with constant coefficients that w obeys has as many terms as
  stop 20 lists distinct eigenvalues: 2, 3, 4, 4, 6 (tetrahedron, octahedron, cube, icosahedron,
  dodecahedron), found as the rank of the 7 by 7 table of w(i + j).
- E2. Friezes. For a cyclic sequence a_1 .. a_n put row(0) = 1 everywhere, row(1)(i) = a_i and
  row(k+1)(i) = a_(i+k) row(k)(i) - row(k-1)(i) (indices mod n; row(-1) = 0). Say the frieze closes if
  rows 1 to n-3 are positive, row n-2 is 1 everywhere and row n-1 is 0 everywhere. (a) For every
  triangulation of the n-gon by diagonals, n = 4 to 8, the sequence a_i = number of triangles at corner
  i gives a closing frieze of whole numbers, and every solution of V(j+1) = a_j V(j) - V(j-1) has
  V(j+n) = -V(j). The triangulations number 2, 5, 14, 42, 132 and give as many different sequences; up to
  rotation and reflection 1, 1, 3, 4, 12 (recalled). (b) Conversely, for n = 4 to 7, of all sequences with
  entries from 1 to n-2 exactly 2, 5, 14, 42 close, and they are those of (a). (c) For stop 1's
  regular n-gon, n = 5 to 12, with d_k the distance between corners k apart: the constant sequence
  a_i = d_2/d_1 = 2 cos(pi/n) closes, its row k being d_(k+1)/d_1 everywhere; so
  d_(k+1) = (d_2/d_1) d_k - d_(k-1) and d_k^2 - d_(k-1) d_(k+1) = d_1^2 (Ptolemy), to 1e-9.
- E3. Recurrences that repeat. With exact fractions and 100 random starts each: (a) x(n+1) =
  (1 + x(n))/x(n-1) has period 5 (positive starts); x(n+1) = x(n)/x(n-1) period 6;
  x(n+1) = (1 + x(n) + x(n-1))/x(n-2) period 8 (positive starts); x(n+1) = |x(n)| - x(n-1) period 9
  (any starts). (b) x(n+1) = (a + x(n))/x(n-1) with a = 2, 3, 1/2 does not return within 50 steps for
  any of 20 positive starts each, but keeps (1 + x)(1 + y)(a + x + y)/(x y) exactly constant along
  consecutive pairs (x, y). (c) The pentagon recurrence x(n+1) = (1 - x(n))/x(n-1) has period 5 (starts
  in (0, 1) and beyond); from x(1) = x, x(2) = 1 - x y (0 < x, y < 1) its cycle is x, 1 - xy, y,
  (1 - y)/(1 - xy), (1 - x)/(1 - xy), and Rogers's dilogarithm L(x) = Li2(x) + (1/2) log x log(1 - x)
  summed over the cycle is pi^2/2 = 4.9348022005 (to 1e-10, 100 random x, y). Also L(1/phi) = pi^2/10 = 0.9869604401,
  L(1/phi^2) = pi^2/15 = 0.6579736267, L(1/2) = pi^2/12 = 0.8224670334 (to 1e-12), 1/phi being the constant
  solution of the recurrence and the ratio of side to diagonal in stop 1's pentagon.
- E4. The pentagram map T sends a polygon with corners v_0 .. v_(n-1) to the polygon whose corner i is
  the crossing of the lines v_(i-1) v_(i+1) and v_i v_(i+2). Two polygons are called projectively
  equivalent if a projective map of the plane (a 3 by 3 matrix on homogeneous coordinates) carries the
  corners of one to those of the other in order, after a rotation or reflection of the labels.
  (a) For stop 1's regular n-gon with circumradius 1, n = 5 to 12, T gives a regular n-gon of
  circumradius cos(2 pi/n)/cos(pi/n) (0.381966, 0.577350, 0.692021, 0.765367, 0.815207, 0.850651, 0.876769, 0.896575), turned by pi/n, to 1e-9.
  (b) For 50 random convex pentagons, T(P) is projectively equivalent to P (to 1e-8). (c) For 50 random
  convex hexagons, T(T(P)) is projectively equivalent to P (to 1e-8), and T(P) is not for at least 45
  of them.
- E5. (a) Schroeder's equation for f(x) = 4x(1 - x) at 0: s(f(x)) = 4 s(x) is solved by
  s(x) = arcsin(sqrt x)^2 = x + x^2/3 + 8x^3/45 + 4x^4/35 + ... (for x <= 1/2), and Koenigs's limit
  4^n g^n(x), g(x) = (1 - sqrt(1 - x))/2 the inverse of f near 0, equals it at x = 0.1, 0.3, 0.5, 0.9 (to
  1e-10). h(x) = sin^2(sqrt 2 arcsin sqrt x) is a square root of f under composition: h(h(x)) = f(x) for
  x from 0.01 to 0.80 (to 1e-12). (b) Chebyshev's polynomials, T_0 = 1, T_1 = x, T_(n+1) = 2x T_n - T_(n-1),
  satisfy T_m(T_n(x)) = T_(mn)(x) exactly, as polynomials with whole coefficients, for m, n = 1 to 6.
  (c) Abel's equation: for f(x) = x - x^2 and x_0 = 1/2, 1/x_n - n - log n tends to a constant between
  1.3 and 2.0 (changing by less than 1e-3 between n = 10^5 and 10^6), so that |n x_n - 1| at n = 10^6
  lies between 1.4e-5 and 1.7e-5. (d) The gamma function. F(x) = Gamma(x)(1 + e sin 2 pi x) satisfies
  F(x+1) = x F(x) and F(1) = 1 (to 1e-12 relative) for e = 0.1, 0.01, 0.001, but is not log-convex: the
  second derivative of log F at x = k + 1/4, which is trigamma(k + 1/4) - 4 pi^2 e/(1 + e), is first
  negative at k = 1, 3, 26; while the second difference of log Gamma is positive on the whole
  grid 0.1, 0.2, ..., 50. (e) Cauchy's equation f(x+y) = f(x) + f(y). The map f(a + b sqrt 2) = a on
  numbers with rational a, b is additive but wild: among whole a, b up to 1,000 in size with
  0 < a + b sqrt 2 < 0.01 it takes values above 500 and below -500; and with a, b multiples of 1/40 its graph
  meets every cell of the 20 by 20 grid on the unit square. Stability: for f(x) = x + 0.3 sin x the
  largest |f(x+y) - f(x) - f(y)| is 0.3 x 3 sqrt 3/2 = 0.779423 (to 1e-4), f(2^n x)/2^n tends to x, and
  |f(x) - x| <= 0.3 stays below that bound (Hyers).
- E6. (a) Bernoulli's numbers from sum over j < m of C(m+1, j) B_j = -(m+1) B_m: B_2 = 1/6,
  B_4 = -1/30, B_6 = 1/42, B_8 = -1/30, B_10 = 5/66, B_12 = -691/2730 (-691/2730). (b) Euler and Maclaurin:
  H(n) = 1 + 1/2 + ... + 1/n, less log n + gamma + 1/(2n) - 1/(12 n^2) + 1/(120 n^4) - 1/(252 n^6),
  times 240 n^8, is 1 - (240/132)/n^2 to within 0.005: 0.981818 at n = 10 and 0.995455 at n = 20. (c) Sums
  of powers: 1^k + ... + n^k = (1/(k+1)) sum over i of C(k+1, i) B+_i n^(k+1-i) (B+_1 = +1/2), exactly,
  for k = 1 to 10 and n = 1 to 20. (d) Stirling's numbers S(n, k) of the second kind, got as the k-th
  forward difference of x^n at 0 over k!, satisfy x^n = sum of S(n, k) x(x-1)...(x-k+1) (n <= 8, x = 0
  to 12) and add up over k to the numbers of stop 32's topologies in which every open set is closed:
  1, 2, 5, 15, 52, 203 for n = 1 to 6.

## Borrowed theorems

Binet's formula; walks and eigenvalues; Conway and Coxeter on friezes; Ptolemy; Lyness, Todd; Abel's
five-term relation for the dilogarithm (Rogers's form); Schwartz on the pentagram map; Schroeder,
Koenigs, Abel on iteration; Bohr and Mollerup; Cauchy, Hamel; Hyers; Bernoulli, Euler, Maclaurin,
Faulhaber, Stirling.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
