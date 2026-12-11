# data/potential

Built by `atlas.stop35.build`.

- resistances.parquet (each edge 1 ohm): solid, edges_apart, resistance (a fraction, as text), as_decimal, one_value_only.
- networks.parquet: solid, stop1_shape, corners, edges, between_neighbours, corners_less_1_over_edges, between_farthest_corners,
  edges_between_farthest_corners, sum_over_all_pairs, sum_as_decimal, corners_times_sum_of_inverse_stop20_eigenvalues,
  mean_steps_to_the_farthest_corner, edges_times_resistance, potentials_by_layer (JSON), one_potential_per_layer.
- brownian_exits.parquet (regular n-gon of side 1, from the centre, a million walks on spheres): n, walks, mean_time_to_leave,
  standard_error, stop34_largest_u, side_frequencies, largest_departure_from_1_over_n_in_standard_errors,
  through_the_middle_half, its_standard_error, from_the_conformal_map (amendment 1), second_million_* (an independent sample,
  not judged), largest_distance_from_the_middle.
- green_at_the_centre.parquet (edge 1): n, circumradius, value_at_the_centre (of the harmonic function equal to log |x| on
  the boundary), what_extrapolation_changed, stop25_conformal_radius, log_of_radius_times_conformal_radius, difference,
  conformal_radius_from_here.
- gravity.parquet (edge 1, density 1): solid, stop1_shape, volume, inradius, circumradius, potential_at_the_centre,
  with_the_16_point_rule_first_used, half_inradius_times_surface_potential, difference, ball_of_equal_volume, over_the_ball,
  largest_correction_at_6_circumradii, at_8, at_12 (of |x| U/M - 1 over 2,000 directions), fitted_exponent.
- charges.parquet (corners on the unit sphere): solid, stop1_shape, charges, energy, least_energy_recalled,
  energy_less_the_least, largest_force_along_the_sphere, zero_directions_on_the_sphere, negative_directions, most_negative,
  smallest_positive.
- build_log.json (the twisted cube, the descent from the dodecahedron), judge.json.
