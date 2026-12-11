# data/relativity

Built by `atlas.stop23.build`. Units G = c = 1, mass 1, signature - + + +.

- lorentz_checks.parquet: check, cases, largest_error, note.
- wigner_rotations.parquet: u, v (boosts at right angles), rotation_angle, predicted, half_u_v.
- orbits.parquet: closest_approach, speed_factor, p, e (from the nearest and farthest distances), start_error, advance_per_orbit,
  elliptic_formula, difference, second_order_formula, relative_gap_to_second_order, thirty_over_p_squared, first_order_6_pi_over_p.
- solar_system.parquet: quantity, value, first_order, constants.
- light_bending.parquet: impact_parameter, deflection (by quadrature), deflection_times_b_over_4, second_order, gap,
  twenty_over_b_squared, by_integrating_the_ray, relative_difference.
- special_orbits.parquet: orbit, radius, energy, angular_momentum, impact_parameter.
- circular_orbits.parquet: radius, angular_velocity_squared_times_r_cubed, proper_time_over_coordinate_time, sqrt_1_minus_3_over_r,
  largest_change_of_radius.
- free_fall.parquet: from_rest_at, proper_time_to_r_0_0001, pi_r_to_three_halves_over_2_sqrt_2, crossed_the_horizon.
- curvature.parquet: metric, points, largest_riemann_entry, largest_scalar_curvature, einstein_constant_tested, ricci_error,
  squared_riemann_error, constant_curvature_error, einstein_tensor_error, ricci_uu_over_half_laplacian.
- universes.parquet: scale_factor, pressure_over_density, spread, expected, isotropy_error.
- ages.parquet: universe, age_times_H0, expected.
- regge.parquet: shape, name, regular, edges, cells, stop1_f_vector, cells_round_an_edge, smallest_deficit, largest_deficit, action
  (sum of edge length times deficit), volume, radius_of_equal_volume, action_over_round_sphere, seconds.
- kerr_holes.parquet: a, horizon_radius, area_from_the_metric, eight_pi_r_plus, angular_velocity_from_the_metric, spread_over_latitude,
  a_over_2_r_plus, surface_gravity, irreducible_mass, smarr_error, kappa_over_8_pi_from_differences, angular_velocity_from_differences.
- build_log.json, judge.json.
