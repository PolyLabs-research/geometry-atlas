# data/combinatorics

Built by `atlas.stop05.build`. Group and shape names as in data/coxeter.

- fields.parquet: q, p, e, modulus (coefficients of the irreducible polynomial, lowest first; null for prime q), is_field.
- geometries.parquet: geometry ("PG(2,4)"), kind, q, v (points), b (blocks), k (points per block), r (blocks per point),
  lambda (blocks through two points), is_2_design, blocks_meet_in, symmetries (by search), symmetries_by_formula,
  base_points, searches, seconds.
- incidences.parquet: geometry, block, point.
- steiner_triple_systems.parquet: points, labelled_systems, symmetries_of_one, v_factorial_over_symmetries, unique, one_system.
- plane_orders.parquet: order, prime_power, bruck_ryser_excludes, status, status_known_by.
- arrangements.parquet: group, rank, mirrors, built, flats, flats_per_rank, characteristic_polynomial (highest power first),
  expected_polynomial, regions, group_order, moebius_abs_per_rank, stop3_fixed_space_counts, rank2_flat_sizes (JSON),
  pairs_of_mirrors, pairs_covered_by_rank2_flats, bases (null above 3 million subsets), seconds.
- flats.parquet: group, flat (0 = the whole space), rank, mirrors (how many contain it), moebius, mirror_set (hex bit mask).
- shape_h_vectors.parquet: shape, dim, simple, simplicial, f_vector, h_vector, g_vector (text: they can pass 64 bits),
  dehn_sommerville_ok, g_nonnegative, m_sequence_ok.
- coxeter_statistics.parquet: group, rank, order, descent_counts, h_of_fully_ringed_polytope, length_counts,
  length_counts_from_degrees, longest_length, longest_elements, stop1_reflections.
