# data/measure

Built by `atlas.stop30.build`.

- cantor_covers.parquet: k, length_left_after_k_steps, closed_cells_of_length_3_to_minus_k_meeting_the_set, their_total_length.
- fat_cantor_covers.parquet (middles of length 4^-n removed): m, cells_inside_the_gaps (of length 2^-m), total_length_of_cells_meeting_the_set,
  excess_over_one_half, excess_over_sqrt_of_cell_length.
- staircase.parquet: quantity, value, expected.
- cantor_fourier.parquet: n, size_of_the_coefficient_at_3_to_the_n, product_of_cosines.
- flake_ratios.parquet: shape, stop1_shape, corners, size_of_an_edge_in_the_difference_body, touching_ratio, expected_ratio, similarity_dimension.
- correlation_dimensions.parquet (40,000 sampled points): set, maps, ratio, similarity_dimension, points, dimension_from_pairs,
  relative_difference, pairs_at_the_smallest_distance.
- cell_counts.parquet: set, k, cells_of_side_3_to_minus_k (whose inside meets the set), expected, images_of_the_unit_cube.
- iterated_integrals.parquet ((x^2 - y^2)/(x^2 + y^2)^2 on the unit square): order, value, expected.
- absolute_integral.parquet: e, integral_of_the_absolute_value_over_e_1_squared, expected.
- sphere_identities.parquet: d, area_times_gamma_over_2, pi_to_the_d_over_2, volume_by_slices, stop6_volume.
- limits_of_integrals.parquet: family, n, integral, expected, largest_value.
- sphere_coordinate.parquet: d, variance, one_over_d, band_measure (within 2/sqrt d), incomplete_beta, sampled_band, standard_error, sampled_variance.
- shells.parquet: d, share_of_the_ball_in_the_outer_shell_of_thickness_1_over_d, one_minus_1_over_e.
- cube_and_ball.parquet: d, stop6_ball_volume_over_2_to_the_d, sampled_share, standard_error.
- random_rotations.parquet (a million uniform rotations): quantity, value, expected, standard_error.
- su2_characters.parquet: j, k, by_quadrature, expected, sampled, standard_error.
- solid_rotation_groups.parquet: solid, stop1_shape, all_symmetries, rotations, mean_trace, mean_squared_trace,
  mean_number_of_corners_left_in_place, angles_in_degrees (JSON {angle: number}), share_turning_at_most_a_quarter.
- build_log.json (the fat Cantor set, the array, the cube in 100 dimensions), judge.json.
