# data/category

Built by `atlas.stop11.build`. G is the group of data/topology/binary_icosahedral (elements numbered as there);
a subgroup kind is named by its order, which is unique among the 12 kinds.

- orbit_objects.parquet: subgroup_order, conjugates, normaliser_order, automorphisms (arrows from the object to itself), arrows_out,
  arrows_in, made_abelian (invariant factors), commutator_subgroup_order, moebius_from_trivial (in the lattice of all 76 subgroups), elements.
- table_of_marks.parquet: source_order, target_order, arrows = number of maps G/H -> G/K = number of cosets of K fixed by H.
- arrows.parquet: source_order, target_order, coset (smallest element a of the coset aK; the arrow sends gH to gaK and the space
  map sends the orbit of x to the orbit of a^-1 x), isomorphism, index, chain_map, degree_in_dimension_3, degree_is_exact_multiple,
  kernel_on_h1, cokernel_on_h1 (invariant factors, from the multiplication table), cone_homology (degrees 0 to 4), cone_as_expected,
  cone_has_no_homology, natural, loops_checked.
- compositions.parquet: source_order, middle_order, target_order, first, second, composite (coset numbers as in arrows).
- burnside_products.parquet: order_1, order_2, double_cosets, decomposition (JSON: subgroup order -> number of orbits of that kind),
  points, points_expected, marks_multiply.
- hurewicz.parquet: subgroup_order, loops_are_cycles, homomorphism, kernel_is_commutator_subgroup, classes_reached, order_of_h1, onto, pairs_checked.
- group_homology.parquet: subgroup_order, made_abelian, group_homology_degrees_0_to_8 (spliced resolution),
  bar_resolution_degrees_0_to_3 (empty for orders 1 and 120), bar_seconds, space_cohomology (degrees 0 to 3).
- schema_tables.parquet: table, rows, columns, declared_arrows.
- schema_arrows.parquet: table, column, target, target_key, rows, distinct_values, missing, dangling_values, examples_of_dangling (JSON), total_function.
- schema_triangles.parquet: table, first, through, then, direct, rows, mismatches (first then `then` should equal `direct`).
- build_log.json, judge.json.
