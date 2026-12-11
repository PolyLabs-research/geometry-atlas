# data/dynamics

Built by `atlas.stop27.build`.

- three_gaps.parquet (points k a mod 1, k < N, N = 2 to 2,000): rotation, largest_number_of_lengths, cases_with_three_lengths,
  cases_with_two_lengths, cases_with_one_length, largest_error_of_largest_equals_sum.
- return_times.parquet (rotation by (sqrt 5 - 1)/2, arc [0, 0.1)): return_time, times_seen, is_fibonacci, returns, mean_return_time.
- continued_fraction.parquet (a random fraction, seed 27): digits_of_numerator_and_denominator, partial_quotients, frequency_of_1,
  frequency_of_2, frequency_of_3, geometric_mean, largest_quotient, quotients_times_levy_constant_over_log_denominator.
- gauss_map_forgetting.parquet (stop 24's matrix applied to the uniform density): step, density_at_1, distance_from_limit,
  ratio_to_previous, stop24_second_eigenvalue.
- feigenbaum.parquet (logistic map): n, R (1/2 has period 2^n), ratio_of_differences, distance_d (from 1/2 to the nearest cycle
  point), ratio_of_distances, return_error.
- logistic_periodic_points.parquet (r = 4): n, solutions_of_f_n_x_equals_x, two_to_the_n, found_with_the_coarse_grid_first_used, grid_points.
- logistic_statistics.parquet (r = 4, a million steps from 0.3): quantity, value, expected.
- chebyshev_compositions.parquet (stop 6's polynomials for the circle): m, n, composition_equals_T_mn, both_orders_agree.
- period_three_window.parquet: r, solutions_of_f3_x_equals_x, one_plus_sqrt_8.
- sharkovskii.parquet (r = 3.83): period, points_of_exactly_this_period (found), cycles, one_point, its_return_error.
- golden_mean_words.parquet: n, words (no two neighbouring 1s), rings (the same, closed), ratio_to_previous.
- cat_periodic_points.parquet: n, determinant (of the n-th power minus 1), points_counted, trace_of_power_minus_2.
- cat_grid_periods.parquet: N, period.
- mixing.parquet (100,000 points from [0, 0.01]^2, 10 x 10 boxes): map, step, chi_squared_per_degree_of_freedom, boxes_occupied.
- polygon_billiards.parquet (circumradius 1): n, stop1_shape, bounces, length_of_the_midpoint_path, n_sin_2_pi_over_n,
  twice_stop1_area, closing_error, directions_of_a_generic_path, expected_directions.
- ellipse_billiard.parquet (half-axes 2 and 1): quantity, value, expected.
- billiard_sensitivity.parquet (two paths 1e-9 apart in direction): table, bounce, separation.
- lorenz_rest_points.parquet (s = 10, r = 28, b = 8/3): quantity, value, expected.
- lorenz_lyapunov.parquet (200 orbits of length 20): exponent, value, standard_error_over_the_orbits, recalled.
- build_log.json (the window at r = 3.83, the Lorenz sums), judge.json.
