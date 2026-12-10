# Stop 12 report: manifolds and cell complexes

2026-12-10. Predictions: docs/stop-12-predictions.md (commit 45fd52c, before any code).
Verdicts: data/manifolds/judge.json. Sources: docs/sources.md rows 193 to 210.

## Result

6 of 6 predictions held.

| | Prediction | Result |
|---|---|---|
| M1 | The group presented by the cells has the subgroup's order and maps onto it | held (42 spaces; Poincare's sphere: order 120 with H1 = 0) |
| M2 | Census: 42 classes of freely acting subgroups, 23 kinds up to mirror image, 4 equal to their mirror; the 10 non-cyclic kinds | held |
| M3 | The 13 cyclic kinds are the lens spaces L(1,1), (2,1), (3,1), (4,1), (5,1), (5,2), (6,1), (10,1), (10,3), (12,5), (15,4), (20,9), (30,11) | held |
| M4 | Linking classes 1, 1, 1, 1, 2, 1, 1, 3, 5, 1, 1, 1; so L(5,1) and L(5,2) differ, L(10,1) and L(10,3) differ | held |
| M5 | Surfaces of PSL(2, p): genus 0, 0, 3, 26, 50; the 7-point torus; every surface fits the classification | held (11 surfaces) |
| M6 | Products of spheres: Kuenneth's Betti numbers; S2 x S2 has intersection form [[0, 1], [1, 0]] | held (7 products) |

M2, M3 and M4 were open: the lists were worked out on paper from the group's angles and from the classical
list of groups that can act freely, then found by exhaustive search. The census counts and several linking
numbers were seen in a self-test of the tools, after the predictions were committed and before the build.
M5's classification check and M6 are fixed by theorems; they test the constructions.

## What was built (data/manifolds/)

- census (42 rows): one row for each class of freely acting subgroups of the 600-cell's 7,200 rotations:
  cells of the quotient, homology, the group made abelian, the presentation read off the cells and its
  order, the lens space type, the linking number, the mirror class, and the rotations themselves.
- surfaces (11 rows), products (7 rows).

## The census

Of the 7,200 rotations, 6,061 move every point. 958 subgroups made of such rotations were examined; they
fall into 42 classes, 23 up to mirror image:

| group order | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 15 | 20 | 24 | 30 | 40 | 60 | 120 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| kinds | 1 | 1 | 1 | 1 | 2 | 1 | 1 | 2 | 2 | 1 | 2 | 2 | 1 | 1 | 2 | 2 |

13 are lens spaces, 5 are stop 10's one-sided quotients by non-cyclic groups, and 5 are new: quotients by
a non-cyclic group on one side times a cyclic group on the other (orders 24, 40, 60, 60, 120). The two of
order 120 have a single vertex: the group moves the 600-cell's vertices simply transitively.

## Which invariant sees what

| pair | homology | fundamental group | linking class |
|---|---|---|---|
| 3-sphere and Poincare's sphere | same | orders 1 and 120 | not defined (H1 = 0) |
| L(5,1) and L(5,2) | same (Z5) | same (Z5) | 1 and 2 |
| L(10,1) and L(10,3) | same (Z10) | same (Z10) | 1 and 3 |
| L(12,5) and the quotient of order 60 with H1 = Z12 | same | orders 12 and 60 | 5 and 1 |
| L(20,9) and the quotient of order 60 with H1 = Z20 | same | orders 20 and 60 | 1 and 3 |
| L(15,4) and the quotient of order 120 with H1 = Z15 | same | orders 15 and 120 | 1 and 2 |
| L(4,1) and the quotients by the binary dihedral groups (H1 = Z4) | same | orders 4, 12, 20 | all 1 |

The linking number is computed on the barycentric subdivision (14,400 small tetrahedra), where every
simplex has a natural order of its vertices that all rotations respect; it is the sum over tetrahedra of
a(first edge) times the "carry" of a on the last triangle.

## How the fundamental group is read off the cells

Take a spanning tree of the quotient's edges. Every other edge is a generator; every triangle is a relation
between its three edges. That gives 3,162 generators over the 42 spaces; removing those that a relation
kills or identifies leaves at most 11 per space. Coset enumeration then counts the group's elements.
For the quotient by all 120 quaternions: 6 generators, 10 relations, 120 elements, and no abelian quotient.

## Surfaces and products

- PSL(2, p) acts on a triangulated surface with (p^2 - 1)/2 vertices: tetrahedron (p = 3), icosahedron (5),
  Klein's quartic (7; genus 3), then genus 26 and 50.
- The 14 triangles D + i and -D + i, for stop 7's difference set D = {0, 1, 5} mod 7, close up into a torus
  on which all 21 pairs of the 7 points are edges.
- Products of sphere boundaries of simplices, up to S3 x S3 (25 vertices, 500 top simplices).

## Joins to earlier stops

- Stop 10: the 12 one-sided classes have the cells and H1 of stop 10's table. Stop 11: quotient complexes,
  Smith form, fundamental cycle.
- Stop 1: tetrahedron, octahedron and icosahedron surfaces; the cell counts of X(3) and X(5).
- Stop 5: the Fano plane's 168 symmetries = the order of PSL(2, 7). Stop 7: the difference set mod 7.

## Not predicted, read from the data

- With its sign kept, the linking number tells a space from its mirror image in 13 of the 15 kinds that
  differ from their mirror and have cyclic H1. It cannot for L(5,1) and L(10,1), where -1 is a square.
- In every pair of census spaces with the same H1 of order 12, 15 or 20, the linking classes differ.
- The three kinds with H1 = Z4 and the two with H1 = Z3 share a linking class; only the fundamental group
  separates them.

## Limits

1. All 3-manifolds here are quotients of one triangulated sphere. No hyperbolic manifolds, no knots or links,
   no surgery, no connected sums.
2. Dimension 4 only as products; the one intersection form is that of S2 x S2. No complex projective plane,
   no K3 surface, nothing about smooth structures.
3. The linking number is computed only when H1 is cyclic (18 of 23 kinds); three kinds have H1 with two factors.
4. Non-orientable surfaces only with one crosscap (projective planes).
5. Group names are labels; what is computed is the order, the abelian quotient and the sizes of the two factors.
6. The coset enumeration routine was written from memory and is validated only by getting 42 orders right.

## Reproduce

    uv run python -m atlas.stop12.build   # a few seconds; needs data/topology, data/coxeter, data/combinatorics, data/numbers
    uv run python -m atlas.stop12.judge
