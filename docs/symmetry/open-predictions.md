# Why the open shapes hold: predictions before any code

2026-12-13. Michael: "c first then a then b"; this is (a), chase the open shapes of docs/symmetry/beyond-report.md. Written and
committed before scripts/open_data.py exists.

## Where we are

Ten shapes hold P at plain edge weights although the uniqueness argument does not reach them (u >= 2): the grand antiprism, and
three generic orbit polytopes each of the rotation groups A4+, B4+ and F4+. At plain weights:
- the slowest symmetric drawing R* is a convex copy with the same network, and it is theta2-spectral;
- but its Izmestiev matrix is not lambda_2 I - L.

An unregistered look (beyond-report) found that a convex slowest symmetric drawing is not enough. Some positive weightings that
keep R* as an eigen-drawing put a non-symmetric pattern below it.

Looked at before writing (structure only, not outcomes): the grand antiprism's three edge kinds.
- Kind 1: 200 edges, 4 at each corner. Removing it splits the shape into its two rings of 50 corners, so these edges join the
  rings.
- Kinds 0 and 2: 200 and 100 edges, 4 and 2 at each corner, inside the rings.

So the pattern "one ring against the other" has eigenvalue exactly 8 w_1 (w_1 = weight on the joining edges), whatever the other
weights.

## Idea to test

P at plain weights is not about convexity alone. The weighted network fails only when some kind of edge is starved, so that a
"bottleneck" pattern (whole clusters of corners moving against each other) undercuts the coordinate pattern. Plain weights starve
nothing. This predicts:
- failures sit near the edges of weight space;
- the failing pattern is a cluster pattern of lower multiplicity than the coordinate pattern;
- plain weights have a wide margin.

## Setup

- Weighted network L_w: weight w_k on every edge of kind k (kinds = edge orbits under the shape's full symmetry group).
- P_w: the smallest eigenvalue of L_w on symmetric fields equals lambda_2(L_w).
- R*(w): the slowest symmetric drawing.
- "Convex copy": R*(w)'s exact hull edges are the shape's network.

Shapes and samples:
- Open shapes:
  - the grand antiprism;
  - one generic orbit polytope each of A4+, B4+ and F4+ (fresh random points; their network must match beyond-report's counts:
    270, 864 and 2592 edges).
- Controls covered by the argument:
  - the truncated icosahedron and truncated icosidodecahedron (3d-0014, 3d-0016) and 4d-0012 (60 corners, 3 rings), with
    Wythoff mirrors;
  - the snub cube (u = 1, no mirrors).
- Weightings:
  - Grand antiprism: every point of the weight triangle with step 1/60 (all weights positive) for P; step 1/20 for the convexity
    of R*(w).
  - Each 4D orbit: 300 random weightings (uniform on the simplex) and 100 within 20% of plain (each weight uniform in
    [0.8, 1.2]).
  - Each control: 200 random weightings.
- The convex redrawings of the grand antiprism: its symmetric drawings form a one-parameter family (360 steps). Those that are
  convex copies give Izmestiev weights, which are points in the weight triangle.

## Checks, with the expected result (each holds only if every case holds)

- O1 (sure, by the argument): Wythoff controls. P_w holds at all 3 x 200 weightings, and R*(w)'s ring weights are all positive.
- O2 (sure in this direction): snub cube. At every weighting where R*(w) is a convex copy, P_w holds.
- O3 (sure, Izmestiev): grand antiprism. At the Izmestiev weights of every convex symmetric redrawing, P holds, and the slowest
  symmetric drawing is that redrawing.
- O4 (less sure): grand antiprism. Wherever P_w fails on the grid, the slowest pattern is one ring against the other (simple,
  eigenvalue 8 w_1). So P_w fails exactly where 8 w_1 < (smallest symmetric eigenvalue). No other pattern ever undercuts first.
- O5 (less sure): grand antiprism, coarse grid. Some weightings with R*(w) a convex copy fail P, and no weighting where P holds has
  a non-convex R*(w). That is, the convex region strictly contains the P region.
- O6 (less sure): 4D orbits. In every failing weighting, the slowest pattern has multiplicity below 4: a smaller pattern than the
  coordinates.
- O7 (less sure): margin. For all four open shapes, P holds at every weighting within 20% of plain.

## Read, not predicted

- The share of each weight simplex where P holds.
- The grand antiprism's threshold on the joining edges, with the other two kinds at weight 1.
- The ratio of the next pattern's eigenvalue to lambda_2 at plain weights.
- For the 4D orbits, what the failing patterns look like: multiplicity, which corners move together, and which edge kind is
  starved.
- The snub cube's other direction.
