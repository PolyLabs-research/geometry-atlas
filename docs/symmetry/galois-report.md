# Galois twins: report

2026-12-14. Michael: "great, continue".
- Predictions: docs/symmetry/galois-predictions.md, commit c936df5, before the code. Amendment 1 (commit 58226cb) made G5 exact
  before the first run.
- Script: scripts/galois_checks.py, about 3 seconds.
- Data: data/symmetry/galois_checks.json, and data/symmetry/galois_drawings.json (coordinates of the 3D drawings).

## Result: 6 of 6 held

| | Check | Result |
|---|---|---|
| G1 | every conjugate of θ₂ is an eigenvalue with multiplicity exactly d (7 graphs) | held: 3, 3, 3, 4, 4, 4, 4 for every conjugate |
| G2 | only θ₂'s drawing is convex | held in all 7 |
| G3 | the icosahedron's −√5 drawing is the great icosahedron | held: 12 of 12 vertices extreme, 0 of 30 edges on the hull, equal edges, triangles wind once, vertex figures twice |
| G4 | the snub dodecahedron's two drawings on the other representation have pentagrams | held: all 12 pentagons wind twice, all 80 triangles once, in both |
| G5 | Galois acts on the metric: each edge-length ratio is an exact element g(θ₂) of Q(θ₂), and every conjugate drawing measures g(θ_σ) | held to 1e-9, with both controls failing as they should |
| G6 | control: the θ₂ drawings of the three 3D snubs have all windings 1 | held |

## The twins

**Icosahedron.** From −√5 it is the great icosahedron, the classical case.

**Snub cube.** From 1 - √7 it does to the snub cube what the great icosahedron does to the icosahedron:
- all 24 vertices are still extreme;
- the squares and triangles are unchanged (winding 1);
- no drawn edge lies on the hull;
- every vertex figure winds twice around its vertex.

**Snub dodecahedron.** Four twins, sorted by two independent switches:

| conjugate | representation | pentagonal faces | vertex figures |
|---|---|---|---|
| θ₂ = φ + √(6 + √5) = 4.4879 | the same | pentagons | wind once: the convex snub dodecahedron |
| φ - √(6 + √5) = -1.2518 | the same | pentagons | wind twice |
| φ̄ + √(6 - √5) = 1.3221 | the other (√5 -> -√5) | pentagrams | wind once |
| φ̄ - √(6 - √5) = -2.5581 | the other | pentagrams | wind twice |

The two switches:
- Conjugating within the representation makes the vertex figures wind twice, as from the icosahedron to the great icosahedron.
- Flipping √5 makes a rotation by 72° act as one by 144°, which turns pentagons into pentagrams.

They combine freely.

**In 4D.**
- The snub 24-cell from 2 - 2√7 and the A4+ polytope from 3 - √13 have every vertex extreme and no drawn edge on the hull.
- For B4+ and F4+, the second conjugate keeps 2 of the 9 edges at a vertex on the hull, and the other two conjugates keep none.
- These two are checked at one vertex and its edges, which by symmetry stands for all.

**One pattern in every twin: all vertices are extreme.** The vertex set is again a generic orbit of W+, so its hull is the same kind
of polytope (Proposition 5.2). The drawn edges join vertices that are not neighbours on that hull, because the conjugate eigenvector
lies in a different chamber. This is read, not tested.

## Galois acts on the metric (G5)

The ratios are exact elements of Q(θ₂):
- **Snub cube.** The squared length of the order-3 rotation edges over that of the order-4 rotation edges is (35 - 5θ)/29. That is
  (30 - 5√7)/29 in the convex drawing and (30 + 5√7)/29 in its twin. The half-turn edges over the order-4 ones give (42 - 6θ)/29.
- **Snub 24-cell.** The half-turn edges are exactly 4/5 of the rotation edges, a rational number, so both drawings agree.
- **B4+ and F4+.** The denominators are 488,839 (also twice and four times that) and 56,447.

The test registered first required denominators of at most 10^5, so it would have failed B4+. Amendment 1 replaced it before the
first run.

Behind G1 and G5 is a theorem: the eigenspace projectors of an integer matrix are permuted by the Galois group. So these two held as
expected. They confirm the computation, and the picture on the representation level: the snub dodecahedron's two pentagram twins
come from the conjugate representation.

## Read, not predicted

- **Turning sense.** In both pentagram twins the pentagrams turn the same way as the triangles (signed windings +2 and +1), so both
  are "5/2" in that sense. The snub dodecahedron's same-representation twin reverses the turning of every face (-1), with vertex
  figures -2.
- **The twins are not the uniform star snubs.** Four uniform polyhedra have the snub dodecahedron's faces: the snub dodecahedron,
  and the great snub, great inverted snub and great retrosnub icosidodecahedra. The last three have 12 pentagrams (checked in the
  local Wikipedia copy, 2026-08). So the uniform family has one with pentagons and three with pentagrams, while the spectral twins
  have two of each.
  - The uniform ones are conjugates of the uniform snub's coordinates.
  - The spectral twins are conjugates of θ₂, a number of degree 4.
- **Only the icosahedron's twin has equal edges.** No other twin is a uniform polyhedron. They are star versions with the same graph.

## Fact and assumption

- **Exact:** the G5 ratios in Q(θ₂). Their comparison with the drawings is to 1e-9.
- **Floating point:** the drawings, windings and convexity (by linear programming).
- **By symmetry:** B4+ and F4+ checked at one vertex.
- **Not tested:** that the conjugate eigenvector lies in another chamber. It is read from the pattern.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/galois_checks.py   # about 3 seconds
