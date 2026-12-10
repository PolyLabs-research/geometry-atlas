# data/rings

Built by `atlas.stop14.build`.

- invariant_rings.parquet: group_order, primes, both_primes_agree, generator_degrees, checked_to_degree, invariants_equal_molien,
  molien_equals_stop13, products_are_invariant, products_span_all_invariants, first_relation_degree, predicted_relation_degree,
  relations_at_first_degree, relations_are_multiples_of_one, relations_by_degree (JSON).
- invariants_by_degree.parquet: group_order, degree, invariants, products_of_generators, rank_of_products, products_are_invariant,
  new_generators, relations, molien.
- face_rings.parquet: shape, name, dim, vertices, f_vector, h_vector, degrees_computed, quotient_dimensions, equals_h_vector, stop5_h_vector,
  lefschetz_ranks (rank of multiplication by (sum of variables)^(d - 2j) from degree j to d - j, for j < d/2), lefschetz_full,
  largest_monomial_space, smallest_kept_singular_ratio, largest_dropped_singular_ratio.
- orbit_functions.parquet: algebra, weyl_group, points, weyl_order, functions_up_to_degree, new_in_each_degree, stop5_length_counts, equal,
  both_primes_agree, stop10_flag_manifold_betti.
- groebner_symmetric.parquet: variables, leading_terms (JSON), leading_terms_as_predicted, basis_size, largest_basis_element_terms,
  standard_monomials, standard_monomials_by_degree, stop5_length_counts, power_sums_give_same_basis.
- groebner_points.parquet: curve, p, quotient_dimension, stop13_points_not_at_infinity.
- groebner_elimination.parquet: n, basis_size, elements_without_x_y, is_X_to_n_minus_YZ.
- betti_numbers.parquet: complex, family, vertices, dimension, f_vector, betti_numbers, expected, resolution_length, vertices_minus_dimension,
  symmetric, alternating_sum_matches_hilbert_series, betti_table (JSON: "i,j" -> number of generators of the i-th module in degree j).
- build_log.json, judge.json.
