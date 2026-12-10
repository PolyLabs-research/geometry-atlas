# Stop 13 report: algebraic geometry

2026-12-10. Predictions: docs/stop-13-predictions.md (commit bc58843, before any code).
Verdicts: data/algebraic/judge.json. Sources: docs/sources.md rows 211 to 230.

## Result

7 of 7 predictions held.

| | Prediction | Result |
|---|---|---|
| G1 | Elliptic curves over 34 prime fields: Hasse's bound; classes by number of points = Kronecker's class number; totals 2p + 6, 2, 4, 0; counts over p^2 | held (236,652 curves, 4,940 classes, 1,078 pairs (p, t)) |
| G2 | Genus 2: Weil's bound and the third count from the zeta function; Klein's quartic has 3 points over 2 elements and 24 over 8 | held (68 curves; 12 fields) |
| G3 | McKay's graphs of the 12 groups are affine diagrams, equal to stop 2's matrices and marks; the finite part's Smith form is stop 10's H1 | held (12 groups; stop 2 holds 10 of the diagrams) |
| G4 | Molien's series = the predicted quotient with degrees (2, n, n), (4, 4, 6), (4, 6, 8), (4, 10, 12), (6, 8, 12), (12, 20, 30) | held to degree 80 |
| G5 | The cubic surface: 27 lines and q^2 + 7q + 1 points for q = 4, 7, 13, 16; 3 lines and q^2 + q + 1 for q = 5, 8, 11; 51,840 symmetries | held |
| G6 | Blow-up lattices: 1, 3, 6, 10, 16, 27, 56, 240 classes; roots and Cartan matrices of stop 2; three models of the 27 agree | held |
| G7 | 16 reflexive polygons; 12 with the dual; 5 smooth; the point-count identity for fully ringed polytopes | held (16 polygons, 20 polytopes) |

G1 (b) and (c), G3's joins, G5 and G6's isomorphisms were open: they could have failed. Several numbers
were seen in a self-test of the tools after the predictions were committed and before the build (the 16
polygons, the blow-up counts, the cubic over 4, 5 and 7 elements with its 51,840, the classes for p = 7,
Klein's quartic over 2, 4, 8). G7's polytope identity re-derives something stop 5 had already checked.

## What was built (data/algebraic/)

- elliptic_primes (34), elliptic_traces (1,078: for each p and t the curves, classes and class number),
  elliptic_curves (10,130: every curve for p <= 47), elliptic_extensions (328).
- genus2_curves (68), klein_quartic (12 fields).
- binary_groups (12): character table, McKay matrix, the affine and finite types, Smith form, Molien coefficients.
- fermat_cubic (7 fields), blow_ups (8), twenty_seven (27 rows: lattice class, line over 4 elements, E6 weight).
- reflexive_polygons (16), toric_coxeter (20).

## The pieces, in plain terms

Counting points. Over a field with p elements, an equation has finitely many solutions. For y^2 = x^3 + ax + b
the count N stays within 2 sqrt(p) of p + 1. How many essentially different curves have a given N is a
number from a different subject: the number of classes of quadratic forms of discriminant t^2 - 4p, where
t = p + 1 - N. Stop 7's routine for forms gives exactly the counts found by listing all curves.

Singular points and diagrams. Each of the 12 kinds of subgroup of the 600-cell's group acts on the plane
of two complex numbers; the quotient is a surface with one singular point. Three things about the group
turn out to be one diagram: how its representations multiply (McKay's graph, an affine diagram of stop 2),
the polynomials it leaves fixed (three generators and one relation), and the 3-manifold around the singular
point (stop 10's quotient of the 3-sphere, whose H1 is the Smith form of the diagram's matrix).

| group order | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 20 | 24 | 120 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| diagram | A1 | A2 | A3 | A4 | A5 | D4 | A9 | D5 | D7 | E6 | E8 |
| H1 of the 3-manifold | Z2 | Z3 | Z4 | Z5 | Z6 | Z2 + Z2 | Z10 | Z4 | Z4 | Z3 | 0 |
| degrees of the invariants | 2, 2, 2 | 2, 3, 3 | 2, 4, 4 | 2, 5, 5 | 2, 6, 6 | 4, 4, 6 | 2, 10, 10 | 4, 6, 8 | 4, 10, 12 | 6, 8, 12 | 12, 20, 30 |

The degrees 12, 20, 30 are the icosahedron's vertices, faces and edges; 6, 8, 12 the octahedron's.

The 27 lines, three ways. (1) All 357 lines of the space over 4 elements were tried against
x^3 + y^3 + z^3 + w^3 = 0: 27 lie on it. (2) In the lattice of the plane blown up at 6 points, 27 classes
have self-intersection -1. (3) The smallest representation of E6 has 27 weights. The three graphs
("meets") are the same graph, by explicit matchings stored in the table; its symmetry group has
51,840 elements, the order of stop 1's group E6.

Polygons. A search over sequences of boundary points finds 16 lattice polygons with one interior point.
Each has a dual; the two boundary counts always add to 12.

## Joins to earlier stops

- Stop 7: the form-counting routine and 113 class numbers of its table; the finite fields.
- Stop 2: 10 affine Cartan matrices with their marks; the Cartan matrices and root counts of A4, D5, E6, E7, E8.
- Stop 8: Smith forms. Stop 10: H1 of the 12 quotients of the 3-sphere. Stop 12: 24 = vertices of X(7).
- Stop 1: icosahedron and octahedron face counts; the order of E6; face counts of 20 fully ringed polytopes.
- Stop 3: weights of E6. Stop 5: descent counts and the h-vectors of polygons.

## Not predicted, read from the data

- For all 34 primes every whole number in Hasse's range occurs as a count (a theorem of Deuring).
- Klein's quartic has exactly q + 1 points over 11 of the 12 fields tried; the exception is 8 elements, with 24.
  (Over 7 elements the curve is singular; it has 8 points there.)
- The four reflexive polygons with 6 boundary points are their own duals. For every polygon the sequence
  that describes it adds up to 3k - 12, k being the number of boundary points.
- Between two of the 27 weights of E6 the inner product is 1/3 or -2/3; "meeting" is -2/3.

## Limits

1. Curves of genus 1 and 2 and one curve of genus 3; odd characteristic for the first two. No schemes,
   sheaves or cohomology; no moduli spaces; nothing over the rational numbers.
2. The singularities are those of the 12 groups inside the 600-cell's group. The binary octahedral group
   (type E7) is not among them, nor D6, D8 or A6 to A8.
3. One cubic surface (Fermat's). Other cubic surfaces have other numbers of lines over a given field.
4. Toric geometry only as polygons and one counting identity; the fans themselves are not built.
5. Characters, McKay matrices and Molien coefficients come from floating point and are rounded; the
   largest rounding distance is below 1e-13.

## Reproduce

    uv run python -m atlas.stop13.build   # about a second; needs data/numbers, data/lie, data/linear, data/topology, data/coxeter, data/combinatorics
    uv run python -m atlas.stop13.judge
