# Galois twins: what the conjugates of θ₂ draw. Predictions before the code

2026-12-14. Michael: "great, continue". This is the first of the next steps offered: do the Galois conjugates of θ₂ draw star
versions of the snubs?

## The objects

θ₂ of each graph below is an algebraic integer whose minimal polynomial is stored. Each root θ_σ of that polynomial (each Galois
conjugate) is an eigenvalue of the same graph. An orthonormal basis of its eigenspace gives a drawing of the graph, the way the θ₂
eigenspace gives the convex polytope of Proposition E.

| Graph | Group | Vertices | d | Minimal polynomial of θ₂ (stored) |
|---|---|---|---|---|
| icosahedron (snub tetrahedron) | A3+ | 12 | 3 | t^2 - 5 |
| snub cube | B3+ | 24 | 3 | t^2 - 2t - 6 |
| snub dodecahedron | H3+ | 60 | 3 | t^4 - 2t^3 - 13t^2 + 4t + 19 |
| snub 24-cell | D4+ | 96 | 4 | t^2 - 4t - 24 |
| A4+ orbit polytope (Proposition C) | A4+ | 60 | 4 | t^2 - 6t - 4 |
| B4+ orbit polytope | B4+ | 192 | 4 | t^4 - 8t^3 - 7t^2 + 50t + 40 |
| F4+ orbit polytope | F4+ | 576 | 4 | t^4 - 8t^3 - 10t^2 + 44t + 14 |

Each graph is built as the Cayley graph of W+ with the note's neighbour maps, as in scripts/leads_checks.py.

For the snub dodecahedron, two of the four conjugates, φ̄ ± √(6 - √5), belong to the other three-dimensional representation of the
icosahedral group. There √5 becomes -√5, and a rotation by 72° acts as one by 144°. In every other row the representation is
rational, so all conjugates belong to the same representation.

## Predictions

- **G1 (Galois multiplicities).** Every root of the minimal polynomial is an eigenvalue of the graph with multiplicity exactly d.
  All 7 graphs.
- **G2 (one convex twin).** The drawing from θ₂ is convex: every vertex is extreme, and every edge of the graph is an edge of the hull.
  The drawing from every other conjugate is not convex. All 7 graphs. Both conditions are tested by linear programming.
- **G3 (the classical case).** The icosahedron's drawing from −√5 is the great icosahedron:
  - all 12 vertices are extreme, but none of the 30 graph edges is a hull edge;
  - all edges are equal;
  - every face triangle has winding 1, and every vertex figure (the 5 neighbours, in their cyclic order on the convex drawing) winds
    twice around its vertex, a pentagram.
- **G4 (pentagrams).** In both drawings of the snub dodecahedron from φ̄ ± √(6 - √5), all 12 pentagonal faces become pentagrams
  (winding 2) and all 80 triangles keep winding 1. The faces are those of the θ₂ drawing's hull.
- **G5 (Galois acts on the metric).** For each graph and each ratio of squared edge lengths between two edge types, the values
  r_σ in the conjugate drawings are the Galois images of the θ₂ drawing's value. That is, the polynomial g with deg g < deg θ₂
  and g(θ_σ) = r_σ for all conjugates has rational coefficients, each within 1e-8 of a fraction with denominator at most 10^5.
  - Control, which must fail: for the graphs whose ratios are irrational, giving every conjugate the θ₂ drawing's own ratio makes
    g's coefficients irrational.
  - Control, which must fail: for the snub dodecahedron, swapping the values of θ₂ and φ̄ + √(6 - √5) makes g irrational, since
    that swap is not a Galois symmetry: it breaks the pairs {φ ± √(6 + √5)} and {φ̄ ± √(6 - √5)}.
- **G6 (control of the measures).** The θ₂ drawings of the three 3D snubs have every face winding 1 and every vertex figure
  winding 1.

## Read, not predicted

- The drawings from conjugates in the same representation: snub cube 1 - √7, snub dodecahedron φ - √(6 + √5), snub 24-cell
  2 - 2√7. Whether they are convex, how many vertices are extreme and how many graph edges are hull edges, and their vertex-figure
  windings.
- The vertex figures of the two pentagram drawings, and whether their pentagrams turn with the triangles or against them (5/2 or
  5/3, as in the great snub and the great inverted snub icosidodecahedron).
- Afterwards, a page with the drawings side by side.

## Amendment 1 (written before the first run of scripts/galois_checks.py)

**Why.** G5's test as registered had a flaw. It asked for fractions with denominator at most 10^5 within 1e-8. Below that
tolerance, an irrational number has rational approximations with such denominators, so the test could call it rational. And a true
rational with a large denominator, like the seven-digit ones of Proposition C, would be called irrational.

**G5 now, exact.**
- The θ₂-eigenvector p of T is computed exactly in the number field Q(θ₂) = Q[t]/(minimal polynomial):
  - for the Weyl groups, in the basis of simple roots with rational root lengths;
  - for H3, with unit normals, writing √5 as an element of Q(θ₂).
- Each squared edge length (rp - p)^T B (rp - p) is computed exactly, and each ratio to the reference type gives an element g(θ₂)
  of Q(θ₂) with rational coefficients.
- G5 holds if, for every graph, every ratio and every conjugate θ_σ, the value measured in the drawing from θ_σ (built from the
  graph's own eigenspace) equals g(θ_σ) to relative 1e-9.

**The controls, which must fail.**
- For every irrational ratio, the unconjugated value g(θ₂) misses the measured value in every other conjugate drawing by more than
  1e-6.
- For the snub dodecahedron, a pairing that is not a Galois symmetry fails: the value measured in the drawing from
  φ̄ + √(6 - √5) differs from g(φ - √(6 + √5)) by more than 1e-6.

G1 to G4 and G6 are unchanged.
