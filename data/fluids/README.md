# data/fluids

Built by `atlas.stop37.build`.

- pipes.parquet (regular n-gon of side 1; pressure gradient over viscosity = 1): n, stop34_torsion_P, flow_rate, area,
  hydraulic_diameter, friction_times_reynolds (Fanning), largest_speed, largest_over_mean, stop34_lowest_note,
  steady_flow_rate_on_the_mesh, gap_at_6_over_lambda, gap_at_10_over_lambda, rate_of_approach, rate_over_lowest_note
  (the last five for n = 3, 4, 6).
- added_mass.parquet (circumradius 1, density 1; the last row is a 200-gon): n, stop1_shape, panels,
  added_mass_over_displaced_mass, the_other_direction, cross_term, with_half_the_panels, stop25_capacity, from_the_capacity,
  largest_error_of_the_angle_sums.
- sphere_vortices.parquet: solid, stop1_shape, vortices, largest_speed_at_rest, largest_real_part_of_a_rate,
  largest_frequency, zero_rates, directions_of_falling_log_energy, zero_directions_of_log_energy,
  farthest_from_the_corners_to_t_100 (after a nudge of 1e-6).
- water_waves.parquet: quantity, value, expected.
- boundary_layers.parquet: quantity, value, recalled.
- vortex_street.parquet: h_over_a, speed, spread_of_velocities, tanh_over_2a, fastest_growth (the first five rows are the
  judged spacings; the rest scan 0.27 to 0.29).
- build_log.json, judge.json.
