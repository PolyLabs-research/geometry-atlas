# data/realfun

Built by `atlas.stop31.build`.

- takagi_slopes.parquet: m, intervals (2^m), slopes_equal_the_sums_of_signs, mean_slope, variance_of_slopes, largest_slope,
  one_half_minus_integral_of_the_partial_sum (a fraction, as text), T_at_2_to_minus_m_times_2_to_the_m.
- roughness.parquet (Weierstrass: sum of 2^-n cos(3^n pi x); Takagi): function, quantity, value, expected.
- variation.parquet: function, e, variation_on_e_1, turning_points (all of them down to the smallest e, the same in every row).
- staircase_variation.parquet: n, intervals, total_length, two_thirds_to_the_n, total_rise_of_the_staircase (exact),
  every_interval_rises_by_2_to_minus_n, total_length_of_the_images_under_x_plus_staircase,
  total_rise_with_the_floating_point_tool_first_used (kept from the faulty first check).
- question_mark.parquet: x, value, question_mark, expected.
- question_mark_moments.parquet: moment, lower_sum, upper_sum, middle, expected.
- question_mark_slopes.parquet: x, depth (levels of the Stern-Brocot tree), slope_of_the_question_mark_over_the_interval.
- young.parquet: p, q, y, transform (of x^p/p), y_to_the_q_over_q.
- convex_envelope.parquet ((x^2 - 1)^2): x, function, twice_transformed, expected.
- support_and_gauge.parquet: shape, name, dim, corners, facets_of_the_polar, largest_difference_support_minus_gauge_of_polar (20 directions).
- legendre_polygons.parquet: n, largest_difference, points, largest_difference_with_the_check_first_written (kept from the faulty first check).
- inequalities.parquet: inequality, cases, exceptions, note.
- isoperimetric.parquet: shape, stop1_shape, quotient (4 pi area/perimeter^2 or 36 pi volume^2/area^3), expected.
- minkowski_sums.parquet (the five solids, edge 1, in stop 1's positions; 10 pairs and 5 with B = A): A, B, volume_A, volume_B,
  V_AAB, V_ABB (mixed volumes), cubic_coefficient_over_volume_B, relative_error_of_the_cubic_at_t_3, brunn_minkowski_gap,
  minkowski_ratio_V1_cubed (V_AAB^3/(V_A^2 V_B)), minkowski_ratio_V2_cubed, alexandrov_fenchel_ratio_1 (V_AAB^2/(V_A V_ABB)),
  alexandrov_fenchel_ratio_2.
- agm.parquet (from 1 and sqrt 2): step, a, b, half_gap, error_of_the_predicted_relation (the one R5 states, which failed),
  error_of_gap_squared_over_2_a_plus_b (the exact relation).
- thomae.parquet: N, upper_sum, upper_sum_times_sqrt_N, lower_sum, largest_smallest_denominator,
  cells_holding_a_fraction_with_denominator_at_most_10.
- build_log.json (Takagi, Weierstrass, the inequalities, the mean), judge.json.
