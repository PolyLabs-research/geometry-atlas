# data/funceq

Built by `atlas.stop33.build`.

- lucas_open_sets.parquet: n, stop32_open_sets, lucas_number_2n, phi_powers, trace_of_the_matrix_power ([[1, 1], [1, 0]]^(2n)),
  three_times_the_one_before_less_the_one_before_that.
- closed_walks.parquet (graphs of the five solids): solid, stop1_shape, corners, edges_at_a_corner, closed_walks_t_0_to_12,
  all_corners_alike, from_stop20_spectrum, largest_difference, shortest_recurrence, recurrence_holds_to_t_12,
  recurrence_coefficients (JSON c_0 .. c_(r-1): w(t + r) = sum of c_i w(t + i)), stop20_distinct_eigenvalues.
- friezes.parquet (every triangulation of the n-gon, n = 4 to 8): n, diagonals (JSON), triangles_at_each_corner, closes,
  whole_numbers, one_turn_gives_minus_every_solution, largest_entry, rows (JSON: row 0 .. row n-1),
  class_up_to_rotation_and_reflection.
- frieze_counts.parquet: n, triangulations, different_sequences, up_to_rotation_and_reflection, sequences_tried (entries 1 to
  n-2, n <= 7), closing_sequences, they_are_those_of_the_triangulations.
- polygon_diagonals.parquet (stop 1's regular n-gons): n, stop1_shape, side, diagonals_over_side, shortest_diagonal_over_side,
  two_cos_pi_over_n, largest_error_of_the_frieze_rows, largest_error_of_the_recurrence, largest_error_of_ptolemy,
  row_n_minus_2, row_n_minus_1.
- periodic_recurrences.parquet: rule_for_x_n_plus_1, terms_used, starts, periods_found (JSON {period: starts}),
  least_common_period, example (JSON, fractions as text).
- lyness.parquet (x(n+1) = (a + x(n))/x(n-1)): a, starts, returned_within_50_steps, the_quantity_stays_constant.
- rogers.parquet: quantity, value, expected.
- pentagram_regular.parquet: n, stop1_shape, circumradius_of_the_image, spread_of_radii, spread_of_sides,
  turn_over_pi_over_n, spread_of_turns, cos_2pi_over_n_over_cos_pi_over_n.
- pentagram_random.parquet (50 random convex polygons per number of sides): sides, times_applied, polygons,
  equivalent_to_the_start, largest_error_among_those, smallest_error_among_the_others, relabellings_used,
  mean_shrink_of_one_step.
- pentagram_invariants.parquet: sides, polygon, times_applied, product_of_the_first_invariants,
  product_of_the_second_invariants.
- schroeder.parquet (f = 4x(1 - x)): x, koenigs_limit, arcsin_sqrt_squared, series_to_x_6, s_of_f_over_4_s.
- chebyshev.parquet: m, n, T_m_of_T_n_equals_T_mn, degree, largest_coefficient.
- abel.parquet (x - x^2 from 1/2): n, x_n, n_x_n, one_over_x_n_less_n_less_log_n.
- gamma_variants.parquet (F = Gamma(x)(1 + e sin 2 pi x)): e, error_of_F_x_plus_1_equals_x_F_x, F_at_1,
  first_k_with_negative_second_derivative_at_k_plus_quarter, second_derivative_there, second_derivative_one_before.
- cauchy_wild.parquet (whole a, b up to 1,000 with 0 < a + b sqrt 2 < 0.01): a, b, number, f (= a), a_squared_less_2_b_squared.
- bernoulli.parquet: m, bernoulli_number (text). euler_maclaurin.parquet: n, remainder, remainder_times_240_n_8,
  one_less_240_over_132_n_2. power_sums.parquet: k, formula_exact_for_n_1_to_20, sum_to_20.
- stirling.parquet: n, stirling_numbers_k_0_to_n, whole_numbers, x_to_the_n_is_the_sum_over_falling_powers, sum,
  stop32_topologies_with_every_open_set_closed.
- build_log.json, judge.json.
