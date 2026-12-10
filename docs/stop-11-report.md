# Stop 11 report: category theory and homological algebra

2026-12-10. Predictions: docs/stop-11-predictions.md (commit 30f2dff, before any code).
Verdicts: data/category/judge.json. Sources: docs/sources.md rows 176 to 192.

## Result

7 of 8 predictions held. C8 failed and is reported as failed.

| | Prediction | Result |
|---|---|---|
| C1 | Table of marks as calculated by hand; 553 arrows, 201 isomorphisms; composition is a category | held (all 144 entries) |
| C2 | Products of coset spaces: one orbit per double coset, marks multiply; three named cases | held (78 pairs, 753 orbits) |
| C3 | Every arrow gives a chain map; composition and identities respected; degree |K|/|H| in dimension 3 | held (553 arrows, 62,272 composable pairs) |
| C4 | Mapping cone homology = 0, cokernel, kernel, Z/index, 0; values for 41 pairs of kinds; no homology exactly for isomorphisms | held |
| C5 | The path rule is a homomorphism onto H1 with kernel the commutator subgroup, and commutes with every arrow | held (12 spaces, 15,775 pairs; 553 arrows, 1,123 loops) |
| C6 | Group homology of period 4: Z, H made abelian, 0, Z/|H|, 0, ...; a second resolution agrees for orders up to 8 | held (and the second resolution agrees up to order 24) |
| C7 | Cohomology of the 12 spaces: Z, 0, H made abelian, Z | held |
| C8 | Every join column of the atlas has a value in every row; triangles commute | FAILED: 33 of 34 columns; data/lie/cartan.coxeter_group is empty in 2 of 89 rows |

The failure: the two affine Cartan matrices on 2 nodes have the infinite dihedral group as reflection
group, and stop 1's table holds only groups with finite labels. Stop 2's report already says that 87 of
89 matrices map to a stop-1 group; I forgot that when writing C8. The data is as it should be; the
prediction was wrong. The other parts of C8 held: the 4 key columns have no repeats, no value points at a
missing row, and both triangles commute (465 rows).

What each check is worth. C1, C2, C4 (the 41 listed kernels and cokernels) and C6 were open: numbers
written down first and then computed. C3 and C5 check theorems cell by cell (functoriality; Hurewicz and
its naturality); a bug in the code or in the complexes would have broken them. C7 follows from C6's
matrices by transposing them, so it adds little. The table of marks and a handful of cones were seen in
a self-test of the tools, after the predictions were committed and before the build.

## What was built (data/category/)

- orbit_objects (12), table_of_marks (144), compositions (62,272 rows: the whole composition table of the
  category), arrows (553 rows: for each arrow the degree, kernel and cokernel on H1, cone homology, naturality).
- burnside_products (78): how G/H x G/K splits into orbits.
- hurewicz (12): the path rule on each space.
- group_homology (12): homology of each group in degrees 0 to 8 from the spliced resolution, in degrees 0 to 3
  from the bar resolution (orders 2 to 24), and the cohomology of each space.
- schema_tables (79), schema_arrows (34), schema_triangles (2): the atlas as a category.

## The pieces, in plain terms

The category. Objects are the 12 kinds of subgroup H of the 600-cell's group G, each standing for the
coset space G/H. An arrow G/H -> G/K is a map that respects the action of G. There are 553 of them.

The functor. Stop 10 attached a space to each H (the 3-sphere divided by H). Here each arrow becomes a map
between those spaces, written out as a map of cells. "Functor" means that composing arrows and then
mapping gives the same as mapping and then composing; that was checked for all 62,272 composable pairs.

The mapping cone. For a map between two chain complexes the cone is a third complex whose homology
measures the failure of the map to be an isomorphism on homology. For each arrow the cone was built and
its homology computed; it equals what the long exact sequence predicts from the group side (kernel and
cokernel of the map between the two groups made abelian), which was computed separately.

The natural transformation. Two functors go from the category to abelian groups: "H made abelian" and
"H1 of the space". The path rule (walk along edges of the 600-cell from 1 to h, then look at the loop this
becomes in the quotient) maps the first to the second, and it does so compatibly with every arrow.

Two resolutions. The 600-cell's chain complex, repeated end to end, is a free resolution over the group
ring; it gives the homology of each group and shows the period 4. The bar resolution is the standard
one that works for any group; it is far larger (279,841 generators in degree 4 for the group of order 24)
and gives the same groups. That two resolutions agree is the basic theorem of homological algebra.

| order | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 20 | 24 | 120 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| H1 | 0 | Z2 | Z3 | Z4 | Z5 | Z6 | Z2 + Z2 | Z10 | Z4 | Z4 | Z3 | 0 |
| H2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| H3 | 0 | Z2 | Z3 | Z4 | Z5 | Z6 | Z8 | Z10 | Z12 | Z20 | Z24 | Z120 |

The atlas as a category. Tables are objects; a column that names a row of another table is an arrow, that
is, a function from rows to rows. 79 tables (582,815 rows) and 34 such columns were found by the naming
rule declared in advance. This gives a machine-readable map of how the stops join.

## Joins to earlier stops

- Stop 10: the same 12 complexes (cell counts and abelianised groups equal stop 10's table).
- Stop 8: Smith normal form. Stop 9: the extended gcd routine; the Burnside ring is to G-sets what
  stop 9's representation ring is to representations.
- Stops 1 to 10: the schema tables; 21 of the 34 arrows point at stop 1's tables, 13 at stop 2's algebras.

## Not predicted, read from the data

- The Euler characteristic of the category (Leinster's) is 1, as it must be with a terminal object (G/G).
- The Moebius number of the lattice of all 76 subgroups, from the trivial group to the whole group, is 0.
- The bar resolution agrees for orders 10, 12, 20 and 24 as well (not in the prediction).
- Kernel and cokernel on H1 depend only on the two kinds of subgroup, never on which arrow between them.
- Join columns: `group` is a join column in 12 tables, `algebra` in 13, `shape` in 5. Stops 4, 6 and 7
  (summability, special functions, number theory) have no column under the declared names; their joins to
  the geometry go through other columns (dimension, n and k, lattice names) and are not in this map.

## Limits

1. One group. The category, the functor and the natural transformation are all for the 600-cell's group.
2. Categories only at their most concrete: no limits and colimits beyond products of G-sets, no adjoint
   functors, no monoidal or higher categories, no derived or triangulated categories beyond the cone.
3. Associativity of composition was checked on 20,000 sampled triples, not on all of them (it follows from
   the group's associativity, checked at stop 10).
4. The schema map only sees columns with the six declared names. It is a floor, not the full set of joins.
5. The cell maps themselves are not stored (about 1.1 million rows); they are rebuilt from the coset number.

## Reproduce

    uv run python -m atlas.stop11.build   # about 6 minutes (the bar resolution for orders 20 and 24 takes 5 of them)
    uv run python -m atlas.stop11.judge
