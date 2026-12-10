# Stop 13: algebraic geometry. Predictions

Written 2026-12-10 before any stop-13 code existed. Expected numbers: data/expected/stop-13.json. From memory
and hand reasoning. (Before writing, the column names and ranges of five earlier tables were read: stop 7's
class numbers hold the 305 fundamental discriminants up to 996; stop 2 has the affine diagrams up to 9 nodes.)

Algebraic geometry studies the shapes cut out by polynomial equations. Over a finite field such a shape has
finitely many points, so it can be counted outright; that is the main tool here.

## What will be built

1. Elliptic curves y^2 = x^3 + ax + b over the prime fields with 5 <= p <= 151: every curve, its number of
   points, its class up to isomorphism. Curves of genus 2 and Klein's quartic over small fields.
2. The 12 kinds of subgroup of the 600-cell's group as groups of 2 by 2 matrices acting on the plane:
   their character tables, the graph that says how each representation multiplies with the 2-dimensional
   one (McKay's graph), and the polynomials they leave fixed (counted by Molien's series). The quotient of
   the plane by each group is a surface with one singular point.
3. The 27 lines: the cubic surface x^3 + y^3 + z^3 + w^3 = 0 over fields with 4 to 16 elements, every line
   on it found by trying all lines of the space.
4. The same 27 from pure lattice arithmetic (the classes of the plane blown up at 6 points), and their
   relatives for 1 to 8 points, against stop 2's root systems.
5. The 16 lattice polygons with exactly one interior point (reflexive polygons), found by search, and the
   toric surfaces of the five smooth ones.

## Predictions

- G1. (a) Every curve satisfies Hasse's bound: |N - (p + 1)| <= 2 sqrt(p). (b) For every p and every t in
  that range, the number of isomorphism classes of curves with N = p + 1 - t equals the number of classes
  of positive definite quadratic forms of discriminant t^2 - 4p, primitive or not (Kronecker's class
  number), computed with stop 7's routine; on fundamental discriminants this agrees with stop 7's table.
  (c) The number of classes in all is 2p + 6, 2p + 2, 2p + 4, 2p for p = 1, 5, 7, 11 mod 12.
  (d) For p <= 13 the count over the field with p^2 elements is p^2 + 1 - (t^2 - 2p).
- G2. Curves y^2 = x^5 + ax + b of genus 2 over p = 3, 5, 7: |N - (p + 1)| <= 4 sqrt(p), and the count over
  p^3 elements equals what the zeta function built from the counts over p and p^2 elements predicts.
  Klein's quartic x^3 y + y^3 z + z^3 x = 0 has 3 points over 2 elements and 24 over 8 (the number of
  vertices of stop 12's surface X(7)); over fields of characteristic other than 7, |N - (q + 1)| <= 6 sqrt(q).
- G3. McKay's graph of each group is an affine diagram: a cycle of n nodes for the cyclic group of order n
  (a double edge for n = 2), and D4, D5, D7, E6, E8 (affine) for the groups of orders 8, 12, 20, 24, 120.
  Twice the identity minus its adjacency matrix is stop 2's affine Cartan matrix, and the dimensions of
  the representations (1,1,1,1,2 / 1,1,1,1,2,2 / 1,1,1,1,2,2,2,2 / 1,1,1,2,2,2,3 / 1,2,2,3,3,4,4,5,6) are
  stop 2's marks. Dropping the trivial representation leaves the finite Cartan matrix, whose Smith normal
  form gives stop 10's H1 of the 3-sphere divided by the group (for all 12 groups).
- G4. Molien's series of each group is (1 - t^(a+b+c-2)) / ((1 - t^a)(1 - t^b)(1 - t^c)) with (a, b, c) =
  (2, n, n) for the cyclic group of order n, (4, 4, 6), (4, 6, 8), (4, 10, 12) for orders 8, 12, 20,
  (6, 8, 12) for order 24 and (12, 20, 30) for order 120, to degree 80. The last two triples are the
  numbers of vertices, faces and edges of stop 1's octahedron and icosahedron.
- G5. The cubic surface has 27 lines and q^2 + 7q + 1 points for q = 4, 7, 13, 16, and 3 lines and
  q^2 + q + 1 points for q = 5, 8, 11. In each case with 27: every line meets 10 others, there are 45
  triangles and 72 sets of six mutually skew lines; the symmetry group of the configuration has order
  51,840, the order of stop 1's group E6; the four configurations are isomorphic.
- G6. Blow-up lattices: the numbers of exceptional classes for 1 to 8 points are 1, 3, 6, 10, 16, 27, 56,
  240; of roots 0, 2, 8, 20, 40, 72, 126, 240. For 4 to 8 points the simple roots have stop 2's Cartan
  matrix of A4, D5, E6, E7, E8 and the root count is stop 2's. The 27 classes for 6 points, the 27 lines
  over 4 elements, and the 27 weights of E6's smallest representation form the same graph.
- G7. There are 16 reflexive polygons up to lattice equivalence, with 3 to 9 boundary points distributed
  1, 3, 2, 4, 2, 3, 1; boundary points of a polygon and of its dual add up to 12; exactly 5 have no
  boundary point other than vertices (3, 4, 4, 5, 6 vertices). For stop 5's fully ringed polytopes, the
  sum over faces of (q - 1)^(dimension), from stop 1's face counts, equals the sum of h_k q^k from stop 5's
  count of group elements by descents (the point count of the toric variety), for q = 2, 3, 4.

## Borrowed theorems

Hasse and Weil (bounds, zeta functions); Deuring and Schoof (G1b); McKay; Klein (invariants); Cayley and
Salmon (27 lines) and their link to E6; Manin (blow-up lattices and E_n); the correspondence between
polytopes and toric varieties. The names of singularities and surfaces are labels.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails.
