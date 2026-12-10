# Stop 11: category theory and homological algebra. Predictions

Written 2026-12-10 before any stop-11 code existed. Expected numbers: data/expected/stop-11.json. From memory
and from hand calculation; the hand calculation uses two columns of stop 10's table (subgroup orders and
numbers of conjugates), which are computed data.

A category is a collection of objects with arrows between them that can be composed. This stop builds
two categories out of data already in hand, checks the axioms on them, and builds the things category
theory is about: functors (maps of categories), natural transformations (maps of functors), and the
homological algebra that grows out of chain complexes.

## What will be built

1. The orbit category of the 600-cell's group G (the 120 quaternions). Objects: the 12 kinds of subgroup H,
   each standing for the set of cosets G/H. Arrows G/H -> G/K: the maps that respect the action of G.
   The numbers of arrows form the "table of marks".
2. The category of finite G-sets around it: products G/H x G/K split into orbits (the Burnside ring).
3. A functor from that category to chain complexes: G/H goes to stop 10's quotient space of the 3-sphere
   by H, each arrow to a map of spaces, written as a map of cells.
4. What homology does to every arrow: the degree in dimension 3, and the mapping cone (the chain complex
   that measures how far a map is from an isomorphism).
5. A natural transformation: from "the subgroup H made abelian" to "H1 of the quotient space", by sending
   h to the loop that an edge path from 1 to h becomes. Checked against every arrow.
6. Homological algebra over the group ring: the 600-cell's complex, spliced end to end, is a periodic free
   resolution; from it the homology of each of the 12 groups. A second, standard resolution for the small ones.
7. Cohomology of the 12 spaces (the transposed complex).
8. The atlas itself as a category: tables are objects, join columns are arrows, an arrow is a function
   from rows to rows.

## Predictions

- C1. The table of marks is as in the JSON (12 by 12, triangular, last column all 1, first row 120/|K|,
  diagonal 120, 60, 4, 2, 4, 2, 3, 2, 1, 1, 1, 1). In all 553 arrows, of which 201 are isomorphisms.
  Composition is well defined, associative and has identities.
- C2. G/H x G/K has one orbit for each double coset, and the marks of a product are the products of the
  marks, for all 78 pairs. Named cases: G/24 x G/24 = G/24 + G/6; G/20 x G/20 = G/20 + G/4;
  G/12 x G/12 = G/12 + G/4 + G/2 (writing G/n for the coset space of the subgroup of order n).
- C3. Each of the 553 arrows gives a map of cells that commutes with the boundary maps; composing arrows
  composes the maps (all composable pairs); identities go to identities. In dimension 3 each map
  multiplies the fundamental class by |K| / |H|.
- C4. The mapping cone of each arrow has homology 0, C, K, Z/(|K|/|H|), 0 in degrees 0 to 4, where K and C
  are the kernel and cokernel of the map (H made abelian) -> (K made abelian), computed separately from
  the multiplication table. They depend only on the two kinds of subgroup and are as listed in the JSON
  (41 pairs). The cone has no homology at all exactly for the 201 isomorphisms.
- C5. The path rule is a homomorphism from H onto H1 of the quotient whose kernel is exactly the commutator
  subgroup, for all 12 subgroups; and it commutes with all 553 arrows (naturality).
- C6. Group homology from the spliced resolution, degrees 0 to 8: Z, H made abelian, 0, Z/|H|, 0,
  H made abelian, 0, Z/|H|, 0. (Degrees 5 to 8 repeat 1 to 4 by construction; the content is degrees 3
  and 4.) For the subgroups of order at most 8, the standard (bar) resolution gives the same groups in
  degrees 1 to 3.
- C7. Cohomology of each of the 12 spaces: Z, 0, H made abelian, Z in degrees 0 to 3.
- C8. Declared before looking at any table: a column named shape, group, algebra or construction refers
  to the key column of data/coxeter/shapes, data/coxeter/groups, data/lie/algebras,
  data/coxeter/constructions; columns named coxeter_group or weyl_group refer to data/coxeter/groups.
  Prediction: those four key columns have no repeats; every such column, in every table of stops 1 to 10,
  is a total function (no value missing from its target); and every triangle of such arrows commutes
  (at least the one in data/topology/flag_manifolds: algebra then coxeter_group equals weyl_group).

## Borrowed theorems

The long exact sequence of a mapping cone (used to say what C4's homology should be). Hurewicz's theorem
(C5 is a check of it, cell by cell, on 12 spaces). That homology over a group ring does not depend on the
resolution (C6 checks two resolutions against each other). The universal coefficient theorem (C7).

## What would count as a failure

Any entry of the JSON not reproduced; any arrow, pair or triple that breaks a stated identity. A check on
no rows fails. For C8, a column with one of the declared names that holds something else counts as a failure
(of my naming, if not of the data) and will be reported as such.
