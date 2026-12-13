# Does the slowest vibration always carry the shape's own pattern? Outside the catalogue: predictions before any code

2026-12-13. Michael: "Go for it", on my offer to test the open piece of docs/symmetry/vibrations-report.md on shapes outside
stop 1's catalogue, to find what makes it work. Written and committed before scripts/beyond_data.py exists.

## The property under test

A shape here is a set of corners X (centred) with a set of edges, and its full symmetry group G: every orthogonal map taking
corners to corners and edges to edges. L is the Laplace matrix of the corner network (every edge weight 1). A symmetric movement
field moves corner g v by g times the movement of v, for every g in G.

P: the smallest eigenvalue of L on symmetric fields equals lambda_2 (relative 1e-7).

When G fixes no direction (true for every shape below), that eigenvalue is never below lambda_2. So P says that lambda_2's patterns
include a copy of the way the coordinates transform, or of one piece of it when the symmetry splits the coordinate space.

## Looked at before writing

- All 373 catalogue shapes (data/symmetry/vibrations_shapes.parquet): exactly one symmetric eigenvalue equals lambda_2, and lambda_2
  has multiplicity exactly d. So lambda_2's patterns are one copy of the coordinate pattern and nothing else.
- lambda_2 of the 16 catalogue 3D shapes, used for the prisms below. It is below 2 for 11 of them, above 2 for the tetrahedron,
  octahedron and icosahedron, and exactly 2 for the cuboctahedron (the cube is left out: its prism is the tesseract).

## Literature (read today; quotes checked against the papers' text)

- Izmestiev, "The Colin de Verdiere number and graphs of polytopes" (arXiv:0704.0349, Israel J. Math. 2010), Theorem 2.4 and
  Theorem A.10. Shift each facet of a convex d-polytope and differentiate its volume twice. The resulting matrix "has corank d and
  exactly one positive eigenvalue". Its off-diagonal entry is vol_{d-2}(F_ij) / (|v_i| |v_j| sin theta_ij) > 0 for adjacent
  facets and 0 otherwise, and its kernel is the vectors xi_i = v_i . p. Applied to the polar of a shape, the facets become the
  corners. In words: every convex shape has edge weights for which its own coordinates are exactly the second eigenvectors of the
  weighted network, with multiplicity d. (The 3D case is Lovasz 2001.)
- Winter, "Eigenpolytopes, spectral polytopes and edge-transitivity" (arXiv:2009.02179): edge-transitive polytopes are spectral
  for the second eigenvalue. My reading: this is spectral-report's one-orbit rule, since one diagram orbit of rings means one kind
  of edge.
- Ivrissimtzis and Peyerimhoff, "Spectral representations of vertex transitive graphs, Archimedean solids and finite Coxeter
  groups" (arXiv:1106.2509, Groups Geom. Dyn. 2013). Setting: Cayley graphs of finite Coxeter groups (the all-rings shapes) with
  any positive edge weights. There, lambda_2's multiplicity is at least the rank (Prop. 1.9) and exactly 3 in rank 3 (Prop. 1.10).
  Remark 1.11(a): exactly the rank is "likely" for every finite irreducible Coxeter group. For three Archimedean solids with plain
  weights, the lambda_2 drawing is a polyhedron that is "generally not equilateral".

## My derivation (not found in the papers read; it may be known): why it works on every Wythoff shape

Wythoff shape of an irreducible group W; ringed nodes R (k of them), unringed J; seed corner x0; n_i unit mirror normals.

1. Positivity. On symmetric fields, L acts on the seed's movement p (a vector fixed by W_J) as p -> sum over ringed i of
   2 m_i <p, n_i> proj(n_i). Here m_i is the number of edges of kind i at a corner, and proj is the projection onto the vectors
   W_J fixes. In the coordinates a_i = <p, n_i> this is the k x k matrix S D. S_ij = <proj n_i, proj n_j> is the Schur complement
   of the unringed block in the mirror Gram matrix, and D = diag(2 m_i). S has off-diagonal entries <= 0: Gram entries are
   -cos(pi/m) and the inverse of the unringed block is entrywise >= 0. For a connected diagram S is irreducible. So by
   Perron-Frobenius, the smallest eigenvalue is simple and its seed has <p, n_i> > 0 for every ringed i. The slowest symmetric
   field therefore draws the same Wythoff shape with other edge lengths: convex, the same rings, the same network. Call this
   drawing R*.
2. Uniqueness. W-invariant symmetric matrices supported on the network are combinations of I and the k edge-kind adjacency
   matrices (k+1 numbers). Asking such a matrix to kill R*'s coordinates gives k independent conditions at the seed, because the
   projected normals span the fixed space and every a_i is nonzero. So exactly one such matrix exists, up to scale.
3. Both lambda_sym I - L and Izmestiev's matrix of R* are such matrices, so they are proportional, by a positive factor. Izmestiev's
   matrix has exactly one positive eigenvalue and corank d, so the same holds for lambda_sym I - L. Every other eigenvalue of L is
   therefore above lambda_sym, so lambda_2 = lambda_sym with multiplicity exactly d.

If this is right, P and multiplicity d hold for every Wythoff shape of every finite irreducible group, at any positive edge
weights. That would settle Remark 1.11(a) above. Three ingredients can break outside the catalogue:

- positivity, which uses the mirrors;
- uniqueness, which comes from a count: u = (edge kinds) + (corner kinds) - (dimension of symmetric fields) must be 1;
- convexity: Izmestiev needs a convex polytope with exactly this network.

General form used below. Suppose a shape is convex. Suppose also that R*, after scaling each corner kind by a positive number, is a
convex polytope with exactly the shape's network, and that u = 1. Then steps 2-3 go through, with Izmestiev's matrix rescaled by
the corner factors, so P holds with multiplicity d.

## Families

Group = every orthogonal map taking the corner set to itself, found by matching a basis of nearby corners (no group typed in by
hand). Edges of convex shapes = exact hull edges, from a linear program per pair (corner kinds x other corners), carried around by
the group.

- A. Convex, every corner alike, no mirrors needed.
  - The snub cube (24 corners, tribonacci coordinates) and the snub dodecahedron (60; the xi, phi formula, orbit under the 60
    rotations).
  - Hulls of the orbit of a random point under the rotation groups T, O and I (10 each) and under the pyritohedral group T_h
    (10).
  - 4D: the snub 24-cell (the 96 corners of the 600-cell outside an inscribed 24-cell); the grand antiprism (the 600-cell minus
    two completely orthogonal great decagons, 100 corners); random orbits under the rotation subgroups of A4, B4, D4 and F4
    (3 each).
- B. Products and split symmetry.
  - Prisms, p = 3 and 5..24.
  - Antiprisms, p = 4..24.
  - Duoprisms, 3 <= p <= q <= 10, except 4 x 4.
  - Prisms over the 15 catalogue 3D shapes other than the cube. All uniform, unit edges.
- C. Convex, corners not all alike: the 13 Catalan solids, as polar duals of the 11 Archimedean catalogue shapes and the two
  snubs.
- D. Not convex. The corners of a regular shape, linked at one distance class at a time; connected classes only.
  - Regular polygons with p = 5..12, which gives the star polygons.
  - The icosahedron and dodecahedron (the Kepler-Poinsot networks are among these).
  - The 24-cell, tesseract, 600-cell and 120-cell.
  - The shortest class is each shape's own network.

## Checks, with the expected result (each holds only if every case holds)

### The derivation, on the catalogue

- B1. Positivity: for each of the 301 catalogue shapes with 2 or more rings (stored construction), the slowest symmetric field's
  seed has every ringed weight <p, n_i> of one sign, none zero. Derived, so this checks the derivation.
- B2. Uniqueness count u = 1 for all 373 catalogue shapes (stored construction's group, matrices killing R*). Derived.
- B3. Izmestiev's matrix, built from the polar with the diagonal set by balance (the sum over j of M_ij x_j must point along
  x_i). Off-diagonal entries:
  - in 3D, polar edge length / |x_i x x_j|;
  - in 4D, polar 2-face area / (|x_i| |x_j| sin theta).

  The matrix has the balance property, exactly one positive eigenvalue and corank d. This holds for all 16 3D and all 40 4D
  catalogue shapes and for each one's R*. This is the theorem, checked on our data.
- B4. (a) For the same 56 shapes, Izmestiev's matrix of R* is proportional to lambda_2 I - L (relative error below 1e-8).
  Derived. (b) The uniform shape's own matrix is proportional to it exactly when the one-orbit rule holds
  (data/symmetry/spectral_rule.parquet); otherwise its edge kinds get unequal weights.

### Beyond the catalogue

- B5. Family A shapes with u = 1. I expect these to be the snub cube, the snub dodecahedron and the T, O, I orbits; the code
  decides u for each shape.
  - R* is a convex shape with exactly the same network (hull edges match under the corner correspondence).
  - P holds, with multiplicity d.
  - In 3D, Izmestiev's matrix of R* is proportional to lambda_2 I - L.

  Less sure: without mirrors there is no positivity argument.
- B6. Family A shapes with u >= 2. I expect these to be the T_h orbits, the grand antiprism and the 4D rotation-group orbits; the
  snub 24-cell is decided by the code. P holds. Less sure: the argument does not apply to them. Read, not predicted: the
  multiplicity, and whether R* has the same network.
- B7. Family B. P holds (sure: product and circulant structure). R* is flat, lying in one piece of the split coordinate space,
  except at ties. Multiplicities:

  | Shape | lambda_2 | Multiplicity |
  |---|---|---|
  | Prism, p = 3 | 2 | 1 |
  | Prism, p >= 5 | 2 - 2cos(2pi/p) | 2 |
  | Antiprism | 4 - 2cos(pi/p) - 2cos(2pi/p) | 2 |
  | Duoprism, p < q | 2 - 2cos(2pi/q) | 2 |
  | Duoprism, p = q | 2 - 2cos(2pi/q) | 4 (the swap joins the two planes; one edge kind, so R* is the shape itself) |
  | Prism over S | min(lambda_2(S), 2) | 3 for the 11 shapes with lambda_2(S) < 2; 1 for the tetrahedron, octahedron and icosahedron; 4 for the cuboctahedron (a tie) |

  Izmestiev for the 3D prisms and antiprisms at heights 0.5, 1 and 2 times uniform. The weight ratio (polygon edge : side edge)
  is the same at every height:
  - prisms, 1/(1 - cos(2pi/p));
  - antiprisms, (1 + cos(pi/p))/(1 - cos(2pi/p)).

  This is my derivation: the weights must give both pieces of the coordinate space the same eigenvalue. So plain weights (ratio
  1) are reachable only for the cube (p = 4) and the octahedron (antiprism p = 3), which is why the others have multiplicity
  below 3.
- B8. Family C (Catalans). Less sure: R*'s scalar on each corner kind has one sign, and P holds for all 13. Where u = 1 and the
  scalars are positive, the general form applies, and D M(Catalan) D is proportional to lambda_2 I - L. Exact values (my hand
  computation):
  - rhombic dodecahedron: lambda_2 = (7 - sqrt17)/2 = 1.43845, multiplicity 3;
  - triakis tetrahedron: lambda_2 = 5 - sqrt5 = 2.76393, multiplicity 3.
- B9. Family D.
  - (a) P fails for every connected class whose links are obtuse enough, cos theta < -1/(V-1). Sure. Proof: the coordinate
    pattern's eigenvalue in the link network is n cos theta. That is then below the mean of the other nontrivial eigenvalues,
    -n/(V-1), so it cannot be the largest.
  - (b) Star polygons {p/q} with gcd 1 and 2 <= q < p/2, 12 of them: P fails. lambda_2 = 2 - 2cos(2pi/p) with multiplicity 2;
    the coordinates sit at 2 - 2cos(2pi q/p).
  - (c) Exact values. The 600-cell rows come from characters of the binary icosahedral group; the dodecahedron rows from its
    distance-regular recurrences. In the table, phi is the golden ratio and V is the number of corners.

    | Corners, link | P | lambda_2 (mult) | coordinates at |
    |---|---|---|---|
    | icosahedron, 2nd distance (cos -1/sqrt5) | fails | 5 - sqrt5 (3) | 5 + sqrt5 |
    | dodecahedron, 2nd (cos 1/3) | holds | 4 (6) | 4 |
    | dodecahedron, 3rd (cos -1/3) | fails | 3 (4) | 8 |
    | dodecahedron, 4th (cos -sqrt5/3) | fails | 3 - sqrt5 (3) | 3 + sqrt5 |
    | 600-cell, 36 degrees (own network) | holds | 12 - 6phi (4) | 12 - 6phi |
    | 600-cell, 60 degrees | holds | 10 (8) | 10 |
    | 600-cell, 72 degrees | fails | 12 - 4phi (9) | 12 - 6/phi |
    | 600-cell, 90 degrees | fails | 24 (25) | 30 |
    | 600-cell, 108 degrees | fails | 12 - 6phi (4) | 12 + 6/phi |
    | 600-cell, 120 degrees | fails | 15 (32) | 30 |
    | 600-cell, 144 degrees | fails | 12 - 4phi (9) | 12 + 6phi |

  - (d) Not predicted: the other acute classes of the 24-cell, tesseract and 120-cell.
- B10. Two parts (nodal domains), using 20 random directions.
  - (a) Every convex shape here and every catalogue shape: each direction splits the corners into exactly 2 connected parts.
    Sure, by the simplex-method argument.
  - (b) Every class of family D where P holds: exactly 2 for each direction. Sure: lambda_2 patterns have at most 2 parts.
  - (c) Every connected obtuse class of family D: its own corner's direction, slightly nudged, gives more than 2 parts. Sure: all
    that corner's links go to corners on the negative side.
  - (d) The 600-cell's 72-degree class: exactly 2 parts in all 20 random directions, although P fails there. So two parts are
    needed but not enough. Less sure.

## Controls (show the checks can fail)

- C1. Group orders found equal the known ones:
  - 16 catalogue 3D shapes: the largest constructing group;
  - snub cube 24, snub dodecahedron 60;
  - snub 24-cell 576, grand antiprism 400;
  - prisms and antiprisms 4p; duoprisms 4pq (8p^2 when p = q); prisms over S, 2|G_S|;
  - Catalans: their primal's order; random orbits: the group used (no accidental extra symmetry);
  - polygons 2p; icosahedron and dodecahedron 120; 24-cell 1152; tesseract 384; 600-cell and 120-cell 14400.
- C2. Hull edges:
  - equal to the shortest-distance pairs for every uniform convex shape;
  - equal to Qhull's face boundaries for every 3D convex shape;
  - the snub 24-cell has 432 edges and the grand antiprism 500.
- C3. Twisted fields (move g v by det(g) g times the movement of v) on the 16 3D catalogue shapes: the smallest eigenvalue is
  strictly above lambda_2 in every case. Sure: lambda_2 holds one copy of the plain pattern only.
- C4. The general code reproduces the catalogue's fact (one symmetric eigenvalue equal to lambda_2, multiplicity d) for the 16 3D
  shapes under their full groups.
- B4(b), B7 and B9 also show the other checks can fail: unequal Izmestiev weights, flat R* and failing P are all predicted there.

## Read, not predicted

- The snub 24-cell's u.
- How far R* is from the uniform shape (edge-length ratios).
- The random orbits' network types.
- Multiplicities where u >= 2.
- The 120-cell classes.
