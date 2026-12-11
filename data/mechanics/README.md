# data/mechanics

Built by `atlas.stop28.build`. Units: unit masses, G = 1.

- kepler_orbits.parquet (semi-axis 1): eccentricity, largest_change_of_energy, largest_change_of_angular_momentum, largest_change_of_A,
  length_of_A, closing_error, energy, mean_r, one_plus_e_squared_over_2, mean_one_over_r, mean_potential_over_energy.
- kepler_brackets.parquet (random points of phase space): point, energy, error_L_L, error_L_A, error_A_A, L_dot_A,
  A_squared_minus_1_minus_2_H_L_squared, largest_bracket_with_H.
- kepler_shells.parquet: n, energy, L_squared_plus_A_squared_over_minus_2H, n_squared, stop22_shell_dimension,
  stop22_quantum_value_n_squared_minus_1.
- apsidal_angles.parquet (force -r^power, started at r = 1): power, speed_over_circular, angle, pi_over_sqrt_3_plus_n.
- inertia.parquet (edge 1, mass 1): solid, stop1_shape, moment_full, moment_hollow, hollow_over_full,
  largest_departure_from_a_multiple_of_the_identity, volume, area.
- euler_body.parquet (moments 1, 2, 3): spun_about_axis, quantity, value, expected, change_of_energy, change_of_squared_angular_momentum.
- frameworks.parquet (unit masses at the corners, unit springs along the edges): shape, name, dim, vertices, edges, stop20_edges,
  sum_of_squared_frequencies, twice_the_edges, trace_of_stop20_spectrum, motions_without_energy, rigid_motions, freedoms_minus_edges,
  smallest_other_squared_frequency, largest_squared_frequency, seconds.
- simplex_modes.parquet: name, dim, squared_frequency, multiplicity.
- lagrange_points.parquet (mass ratio 0.012150585): point, x, y, jacobi_constant, largest_force.
- triangular_points.parquet: mass_ratio, largest_real_part (of the four eigenvalues), frequencies, formula, one_minus_27_m_one_minus_m.
- figure_eight.parquet: quantity, value.
- polygon_equilibria.parquet (circumradius 1): N, stop1_shape, squared_angular_speed, largest_imbalance, period, return_error (N = 3).
- integrators.parquet (eccentricity 0.6, 200 steps per period, 1,000 periods): method, energy errors, largest_error_of_angular_momentum.
- adiabatic.parquet (frequency 1.5 + 0.5 tanh(t/T)): T, energy_before, energy_after, energy_ratio, frequency_ratio,
  energy_over_frequency_before, energy_over_frequency_after, relative_change.
- foucault.parquet: latitude_degrees, turn_of_the_plane_in_a_day, minus_2_pi_sine.
- build_log.json (stop 22's virial ratios, the figure-eight's exchange), judge.json.
