# data/control

Built by `atlas.stop41.build`.

- networks.parquet (stop 20's 23 polytope graphs, L = degree minus adjacency): graph, stop1_shape, corners, edges, stop20_edges,
  lambda_2, decay_rate_measured (between t = 10/lambda_2 and 20/lambda_2, by the matrix exponential), relative_difference,
  same_window_from_the_eigenvalues_not_judged, best_step_contraction_expected, best_step_contraction_measured, steps_used,
  simplex_one_step_spread, growth_with_too_long_steps, single_corner_rank (exact), stop20_distinct_eigenvalues.
- fewest_corners.parquet (the five solids): solid, largest_multiplicity, sets_of_that_size, sets_that_steer, smaller_sets_that_steer,
  a_set_that_steers, exact_kalman_rank_of_that_set, corners.
- kharitonov.parquet: degree, four_kharitonov_stable, members_stable, members.
- stable_share.parquet (monic, coefficients uniform in [0, 1], a million each): degree, share_stable, standard_error, expected.
- pendulum.parquet: released_at, angle_at_t_20, speed_at_t_20, largest_angle.
- riccati.parquet (Kalman's filter, unit variances): k, prior_variance (fraction), equals_F_2k_plus_2_over_F_2k_plus_1, as_decimal.
- build_log.json (Routh's test, the pendulum's regulator, the loop, the filter's simulation), judge.json.
