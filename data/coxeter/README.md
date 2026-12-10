# data/coxeter

Built by `atlas.stop01.build` and `atlas.stop01.geomcheck`. Edge length is 2 in every coordinate and radius.
Node numbers and ring strings follow the order fixed in docs/stop-01-predictions.md.

## groups.parquet (and groups.csv)
One row per connected Coxeter diagram that is finite, flat or compact hyperbolic.
- group, kind (finite / flat / hyperbolic compact), rank, space
- in_tested_range: false for the polygon groups I2(8) to I2(12), added by family
- edges: JSON list of [node, node, label]; matrix: JSON Coxeter matrix
- eigen_check: kind re-derived from eigenvalues
- finite only: order (orbit route), order_from_degrees, order_direct (null above 400,000),
  coxeter_number, degrees, exponents, reflections, crystallographic, contains_minus_one, number_ring

## constructions.parquet
One row per finite group of rank 1 to 8 and non-empty set of ringed nodes.
- construction ("B3:101"), group, dim, rings, group_order
- f_vector: number of faces of dimension 0 .. dim-1; vertices, edges, facets, vertex_degree
- circumradius (edge 2), euler_sum, euler_ok
- schlafli: set when the diagram is a path ringed at one end
- fingerprint, shape: the distinct shape this construction makes
- facet_types: JSON list of {count, vertices, fingerprint, shape}

## shapes.parquet
One row per distinct shape.
- shape ("4d-0007"), dim, f_vector, vertices, circumradius, regular, schlafli, name (label from memory, often null)
- n_constructions, constructions, groups, largest_constructing_group_order (a lower bound on the symmetry)

## vertices.parquet
shape, i, x1..x8 for shapes with at most 5,000 vertices. Columns past the shape's dimension are null.

## geomcheck.parquet
One row per construction checked by geometry: vertices_geom, pairs_closer_than_edge, edges_geom,
degree_uniform, all_on_hull, facets_geom, facet_sizes_ok, lattice_f (every face counted, or null),
distance_fingerprint, seconds, error.

## judge.json, build_log.json
Verdict per prediction; counts of diagrams tested and timings.
