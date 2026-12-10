# Stop 21: differential geometry. Predictions

Written 2026-12-10 before any stop-21 code existed. Expected numbers: data/expected/stop-21.json. From memory
and hand reasoning. While planning I read the earlier stops' tables and tool code (stop 2's real forms and
dual Coxeter numbers, stop 16's algebras, stop 12's census); nothing of stop 21 had been computed.

Curvature, geodesics and holonomy, on the spaces the atlas already holds: the compact Lie groups, their
symmetric spaces, the spheres and their quotients, surfaces, and curves in space.

## What will be built

1. Curvature of the 31 compact simple Lie groups of stop 2 with the metric given by minus the Killing form,
   from structure constants (matrices for the classical ones, derivations of the octonions and of the
   27-dimensional Jordan algebra for G2 and F4, stop 16's lattice construction for E6, E7, E8). The
   connection is computed from the metric by Koszul's formula for left-invariant metrics, so that metrics
   which are not bi-invariant can be treated the same way.
2. Symmetric spaces G/K from explicit involutions: spheres, complex and quaternionic projective spaces, the
   octonionic projective plane F4/Spin(9), and ten spaces of higher rank including G2/SO(4) and E6/F4.
3. Gauss and Bonnet: total curvature of smooth surfaces by integration; parallel transport round geodesic
   triangles on the sphere and the hyperbolic plane.
4. The Hopf map from the 3-sphere to the 2-sphere, on the 600-cell and the 24-cell.
5. Curves: torus knots, their total curvature, writhe, twist and self-linking.
6. The moment map of complex projective space.
7. Shortest closed geodesics of stop 12's 42 quotients of the 3-sphere.

## Predictions

- V1. For each of the 31 groups, metric = minus Killing form: (a) the Ricci tensor is 1/4 of the metric and
  the scalar curvature is dimension/4. (b) The plane spanned by the real and imaginary parts of a root
  vector has sectional curvature 1/(4 h) for a long root, h the dual Coxeter number of stop 2, and that
  divided by 2 (types B, C, F4) or 3 (G2) for a short root; the numbers of planes of each kind are half
  stop 2's numbers of long and short roots; a plane inside a maximal torus has curvature 0; 200 random
  planes have curvature between 0 and 1/(4 h). (c) For a subgroup K with G/K symmetric and Killing form
  of K equal to c times that of G on K, the left-invariant metric t (minus Killing) on K's directions
  plus (minus Killing) on the rest has Ricci eigenvalues (c + t^2 (1 - c)) / (4 t) on K's directions and
  1/2 - t/4 on the rest (tested at t = 0.5 and 2), and is Einstein exactly at t = 1 and t = c / (2 - c):
  t = 1/11 for SU(3) with SO(3), 1/7 for SU(4) with SO(4), 3/17 for SU(5) with SO(5), 1/2 for SO(5) with
  SO(4), 3/5 for SO(6) with SO(5), 2/3 for SO(7) with SO(6), 3/5 for SU(4) with Sp(2). For SU(2) with a
  circle subgroup (c = 0, Berger's spheres) the eigenvalues are t/4 once and 1/2 - t/4 twice.
- V2. For 26 symmetric spaces with the metric minus Killing form: (a) the two parts have the dimensions
  of a row of stop 2's table of real forms, and brackets go as they should (k with k in k, k with p in p,
  p with p in k). (b) The Ricci tensor is 1/2 of the metric (sectional curvatures from the group's by
  O'Neill's formula). (c) The rank (dimension of the space of elements of p commuting with a generic
  one) is 1 for the spheres and projective spaces; n - 1 for SU(n)/SO(n); min(p, q) for the Grassmannians
  SU(p+q)/S(U(p) x U(q)) and SO(p+q)/SO(p) x SO(q); 3 for Sp(3)/U(3); 2 for G2/SO(4) and E6/F4; it equals the
  rank of the algebra exactly for the rows stop 2 marks as split. (d) Sectional curvature is constant
  1/(2(n - 1)) on the n-sphere; on CP^n, HP^n and the octonionic plane it runs from K/4 to K with
  K = 1/(n + 1), 1/(2(n + 2)) and 1/18 (constant K on CP^1 and HP^1); on the spaces of rank above 1 it runs
  down to 0. (e) On the 16 spaces of rank 1 the geodesics close up after length 2 pi / sqrt(K), K the
  largest curvature. (f) Where stop 2 marks the row hermitian, K has a centre of dimension 1 whose
  generator gives a complex structure on p (square -1 after scaling), and the 2-form it defines is
  invariant under K.
- V3. (a) The integral of the Gauss curvature is 4 pi on ellipsoids with semi-axes (1, 2, 3), (1, 1, 3),
  (2, 3, 3) and 0 on the torus with radii 3 and 1, where the integral of its absolute value is 8 pi; to
  1e-8. (b) Parallel transport round a geodesic triangle turns a vector by the angle sum minus pi, on
  the unit sphere (20 random triangles) and on the hyperbolic plane (20 random triangles, where it is
  negative), to 1e-8. (c) For every group of rank 3 in stop 1 (finite, flat, compact hyperbolic) with
  labels p, q, r, the turn round its triangle, computed in the sphere, plane or hyperbolic plane, is
  pi (1/p + 1/q + 1/r - 1); for the three finite ones, times the order of the group it is 4 pi. (d) For
  stop 12's surfaces X(p), p = 3, 5, 7, 11, 13: the turn round the triangle (2, 3, p), times 6 times the
  number of faces, is 2 pi times the Euler characteristic.
- V4. With h(q) = q u q^-1 for a unit quaternion q and a fixed imaginary unit u: (a) h maps the 3-sphere
  onto the unit 2-sphere, kills the direction of the fibre q exp(u s) and doubles the length of every
  vector orthogonal to it (so the base is a sphere of radius 1/2). (b) Two different fibres, after
  stereographic projection, have linking number +1 or -1 (10 random pairs, the same sign). (c) Taking u
  along an axis of order 5, 3, 2 of the 600-cell's group, the 120 vertices go to the 12 vertices of an
  icosahedron (10 on each), the 20 of a dodecahedron (6 each), the 30 of an icosidodecahedron (4 each) of
  stop 1; the 24-cell's vertices go to a tetrahedron (6 each, axis of order 3) and an octahedron (4 each,
  axis of order 2). (d) The 600-cell has 72 great circles through 10 vertices: 12 disjoint ones for each
  of 6 axes.
- V5. For the curve ((2 + cos qt) cos pt, (2 + cos qt) sin pt, sin qt) with (p, q) = (2, 3), (3, 2), (2, 5),
  (3, 4), (3, 5), (2, 7), (1, 4), (5, 1): (a) the total curvature exceeds 2 pi min(p, q) (Fenchel; Fary and
  Milnor; Milnor's bound by the bridge number). (b) The linking number of the curve with a copy pushed
  off along the torus's normal is pq or -pq, with the same sign for all eight. (c) Writhe plus twist
  equals that linking number, to 1e-3.
- V6. (a) For a point uniform on the unit sphere of C^(n+1), n = 1 to 4, the vector (|z_0|^2, ..., |z_n|^2) is
  uniform on the simplex of stop 1 (Archimedes for n = 1): with 400,000 samples, the means, second
  moments, the shares of the (n+1)! orderings and the probabilities P(x_0 < a) = 1 - (1 - a)^n at
  a = 0.1, 0.25, 0.5 are all within 4 standard errors. (b) The volume of CP^n with curvatures between
  1 and 4 is pi^n / n!, which is stop 6's area of the unit (2n+1)-sphere divided by 2 pi, n = 1 to 9.
- V7. For each of stop 12's 41 classes other than the sphere, the shortest closed geodesic that cannot be
  contracted has length 2 pi / (largest order of an element of the group), computed as the smallest
  displacement of a point by a group element (from the 4 x 4 rotation matrices): pi for projective
  space; 2 pi / n for L(n, q); pi/2, pi/3, pi/5 for the quaternion group and the binary dihedral groups of
  order 12 and 20; pi/3 and pi/5 for the binary tetrahedral and icosahedral; pi/6 and pi/10 for the
  quaternion group x Z3 and x Z5; pi/15 for the other three.

## Borrowed theorems

Koszul's formula; curvature of bi-invariant metrics; Jensen's and D'Atri and Ziller's left-invariant
Einstein metrics; Cartan's symmetric spaces and their ranks; O'Neill's formula for submersions; Gauss and
Bonnet; the Hopf fibration; Fenchel, Fary and Milnor on total curvature; Calugareanu and White's formula
(linking = writhe + twist); Archimedes and Duistermaat and Heckman on the moment map.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances: 1e-8 for curvatures computed
from structure constants unless stated; 1e-6 for extremes found by numerical optimisation; the others as
stated.

## Amendment 1 (2026-12-10, before any stop-21 code existed)

Two counts in V2 are wrong additions of mine. The list named in V2 and in the JSON has 24 symmetric
spaces, not 26: 6 spheres (n = 2, 4, 5, 6, 7, 8; the 3-sphere is left out because the rotation algebra of
4-space is not simple and stop 2 has no row for it), 4 complex and 3 quaternionic projective spaces, the
octonionic plane, and 10 of higher rank. Of these 14 have rank 1, not 16. Nothing had been computed.
V2 stays as written and will be judged against the list (24 and 14); the slip goes on the record.
