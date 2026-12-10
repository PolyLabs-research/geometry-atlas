# data/noncommutative

Built by `atlas.stop15.build`.

- group_algebras.parquet: group_order, classes, degrees, idempotents_orthogonal_error, idempotents_sum_error, block_dimensions_are_squares,
  real, complex, quaternionic (numbers of representations of each kind), quaternionic_degrees, indicator_rounding_error,
  indicators_times_degrees, elements_with_square_one, real_group_algebra (label), sum_of_squared_degrees_is_order, quaternion_relations_in_block.
- group_algebra_blocks.parquet: group_order, degree, indicator, block_dimension (rank of the idempotent), block_over_the_reals (label).
- reflection_group_algebras.parquet: group, order, degrees, all_indicators_plus_one, sum_of_squares, real_group_algebra_blocks, largest_block.
- quaternion_orders.parquet: ring, units_used, rank, closed_under_multiplication, elements_of_norm_one, contains_golden_ratio_and_inverse,
  trace_form, trace_form_determinant, lattice_gram (JSON), lattice_even, lattice_determinant, shortest_vectors, next_shell,
  shortest_are_the_units_and_multiples, simple_roots, lattice_type, cartan_equals_stop2, stop2_roots, stop7_shortest, stop7_next_shell,
  basis (JSON: rows of 8 whole numbers m0, n0, .., m3, n3 with coordinates (m_i + n_i sqrt 5) / 4).
- e8_from_icosians.parquet: vector_times_4 (as above), is_one_of_the_120, twisted_norm.
- clifford_algebras.parquet: generators, square, module_dimension, relations_hold, commuting_algebra_dimension, trace_sum_exact,
  commuting_dimension_by_nullspace, span_dimension, two_to_n, span_is_module_squared_over_commutant, image, whole_algebra (labels).
- hecke_algebras.parquet: group, order, generators, quadratic_relation_holds, braid_relations_hold, at_q_1_group_permutations, poincare_polynomial.
- kazhdan_lusztig.parquet: group, order, pairs_in_bruhat_order, pairs_with_polynomial_not_1, distinct_polynomials (JSON), largest_degree,
  largest_value_at_1, all_coefficients_non_negative, constant_terms_all_1, degree_bound_holds, elements_with_P_e_w_equal_1,
  avoiders_of_3412_and_4231, same_elements.
- kazhdan_lusztig_s4.parquet: x, w (one-line notation), polynomial (coefficients, lowest first).
- quaternion_algebras.parquet: a, b, ramified_places, number_ramified, splits, conic_solution (x, y, z with a x^2 + b y^2 = z^2), solution_found.
- build_log.json, judge.json.
