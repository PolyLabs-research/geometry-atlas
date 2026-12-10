# Stop 12: manifolds and cell complexes. Predictions

Written 2026-12-10 before any stop-12 code existed. Expected numbers: data/expected/stop-12.json. From memory
and from hand reasoning (the lists in M2 and M3 were worked out on paper from the angles of the group's
elements; no cell complex was built to get them).

A manifold is a space that looks like ordinary n-dimensional space near every point. This stop is about
telling manifolds apart: which invariants see what.

## What will be built

1. A census. The 600-cell has 7,200 rotations (x -> a x b^-1 for a, b among its 120 quaternions; stops 10
   and 11 used only b = 1). Every subgroup that moves no point of the 3-sphere gives a closed 3-manifold.
   All such subgroups, up to conjugacy, and the same up to mirror image.
2. For each: cells, homology, and the fundamental group read off the cells (generators = edges outside a
   spanning tree, relations = triangles), with its order found by coset enumeration.
3. The linking form, which separates manifolds that homology and even the fundamental group cannot:
   computed as a cup product with a Bockstein on the barycentric subdivision.
4. Surfaces: the triangulated surfaces made by the groups PSL(2, p) for p = 3, 5, 7, 11, 13 (the first two
   are the tetrahedron and icosahedron), the 7-point torus made from the two Fano planes, and the
   projective planes of stop 10; each classified by orientability and Euler characteristic.
5. Products of spheres as cell complexes, with the intersection form of the 4-manifold S2 x S2.

## Predictions

- M1. For every space of the census the group presented by the cells has exactly as many elements as the
  subgroup, and sending each generator to the group element that its lifted edge needs is a homomorphism
  onto the subgroup. So the fundamental group is the subgroup. For the whole group of 120: fundamental
  group of order 120 with H1 = 0.
- M2. The census has 42 classes of subgroups under the 7,200 rotations, and 23 kinds up to mirror image:
  13 with a cyclic group (M3), 5 one-sided (orders 8, 12, 20, 24, 120, as in stop 10), and 5 two-sided
  products: of orders 24, 40, 60, 60, 120 with H1 = Z2 + Z6, Z2 + Z10, Z20, Z12, Z15. Four kinds equal
  their mirror image (orders 1, 2, and the two below called L(5,2) and L(10,3)). Every space has H3 = Z.
- M3. The 13 cyclic kinds are the lens spaces L(n, q) with (n, q) = (1,1), (2,1), (3,1), (4,1), (5,1), (5,2),
  (6,1), (10,1), (10,3), (12,5), (15,4), (20,9), (30,11), where q is read from the two rotation angles of a
  generator (angles u and v, each of exact order n; q = v/u mod n). H1 = Z/n.
- M4. For a lens space the number l = <a cup Bockstein(a), fundamental class> mod n, for a generator a of
  H1's dual, is a unit mod n, and its class up to sign and squares is the class of q:
  the smallest member of the class is 1, 1, 1, 1, 2, 1, 1, 3, 5, 1, 1, 1 for the 12 lens spaces above
  (n > 1). So L(5,1) and L(5,2) differ, and L(10,1) and L(10,3) differ, though each pair has the same
  homology and the same fundamental group.
- M5. Surfaces from PSL(2, p): (p^2 - 1)/2 vertices, p(p^2 - 1)/4 edges, p(p^2 - 1)/6 triangles, orientable,
  genus 1 + (p - 6)(p^2 - 1)/24 = 0, 0, 3, 26, 50 for p = 3, 5, 7, 11, 13; for p = 3 and 5 the cell
  counts are stop 1's tetrahedron and icosahedron; the group for p = 7 has the order (168) of stop 5's
  Fano plane symmetries. The 7-point torus (triangles D + i and -D + i for stop 7's difference set D
  mod 7) is a closed orientable surface of genus 1 with 7, 21, 14 cells. Every surface in the table is
  fixed by orientability and Euler characteristic: H1 = Z^(2g) if orientable, Z^(k-1) + Z2 if not.
- M6. Products of sphere boundaries of simplices: Betti numbers by Kuenneth (S1xS1: 1,2,1; S1xS2: 1,1,1,1;
  S2xS2: 1,0,2,0,1; S1xS3: 1,1,0,1,1; S2xS3: 1,0,1,1,0,1; S3xS3: 1,0,0,2,0,0,1; S1xS1xS1: 1,3,3,1),
  no torsion. The intersection form of S2 x S2 on the two pulled-back classes is [[0, 1], [1, 0]] up to sign.

## Borrowed theorems

Seifert and Threlfall / Milnor: which groups can act freely on the 3-sphere (used for the hand list in
M2). The classification of lens spaces and their linking forms (M3, M4). Classification of closed
surfaces (M5). Kuenneth (M6). That the cup product with a Bockstein is the linking form in dual clothing.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. M2's counts (42 and 23) are a real
prediction: a subgroup I did not think of, or one I wrongly thought free, breaks it.
