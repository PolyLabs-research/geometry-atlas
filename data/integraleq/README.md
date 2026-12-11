# data/integraleq

Built by `atlas.stop25.build`. G is the kernel min(x, y)(1 - max(x, y)) on [0, 1]; c is the parameter in u - c K u = f.

- fredholm_coefficients.parquet: power_of_c, from_stop24_traces, expected, difference.
- trapezoid_inverse.parquet: intervals, largest_entry_of_product_minus_identity (h G times the second-difference matrix),
  largest_eigenvalue_difference (from h^2/(2 - 2 cos(k pi/n))), largest_eigenvalue, one_over_pi_squared.
- trapezoid_determinants.parquet: c, intervals, determinant (of 1 - c h G), sine_formula (sin(n t)/(n sin t), cos t = 1 - c h^2/2),
  difference, limit (sin(sqrt c)/sqrt c), distance_from_limit.
- fredholm_determinants.parquet: kernel, c, c_note, determinant (from stop 24's Legendre matrices of size 400, exact trace put in), expected.
- resolvent.parquet: c, x, value (solution of u - c G u = 1), expected, difference.
- alternative.parquet (c = 4 pi^2): right_side, c, smallest_singular_value, next_singular_value, least_squares_residual, expected_residual.
- neumann.parquet: c, term, norm, ratio_to_previous, c_over_pi_squared, partial_sum_at_one_half, solution_at_one_half.
- nystrom_smooth.parquet (kernel e^(xy)/2, solution e^x): points, largest_error, factor_from_previous.
- nystrom_kinked.parquet (u - G u = 1): rule, points, largest_error.
- love.parquet: sign, points, u_at_0, u_at_1, u_at_minus_1, integral_of_u.
- abel_powers.parquet: power, x, value (Abel operator applied to t^power), expected, difference.
- abel_squared.parquet: x, abel_twice_of_cosine, pi_times_sine, difference.
- descent_times.parquet (g = 1): curve, start, time (integral of ds/v), expected, difference, by_the_equation_of_motion (cycloid rows).
- abel_projections.parquet: sphere_dim, y, transform_of_the_weight, expected, difference, constant (B(1/2, d/2)), stop6_area_ratio.
- abel_inversions.parquet: sphere_dim, r, recovered, expected, difference.
- ellipse_spectrum.parquet (200 points): a, b, rank_by_size, eigenvalue, expected_size, difference_in_size, sum_with_partner, largest_of_the_rest.
- ellipse_dirichlet.parquet (ellipse (2, 1), boundary values e^x cos y): points_on_the_ellipse, x, y, value, exact, error.
- sphere_single_layer.parquet: sphere_dim, degree, factor, expected, difference, harmonics_stop6.
- polygon_capacity.parquet (circumradius 1): n, stop1_shape, panels_per_half_side, capacity, formula, relative_error,
  capacity_with_half_the_panels, conformal_radius, stop19_conformal_radius, relative_error_of_radius,
  conformal_radius_with_half_the_panels, radius_of_equal_area_stop1, corner_exponent, expected_exponent, panels_in_the_fit.
- segment_capacity.parquet: length, panels_per_half, capacity, expected, density_at_the_centre (both sides together), one_over_2_pi,
  end_exponent, expected_exponent.
- solid_capacity_levels.parquet (edge 1, unit ball = 1): solid, cuts_per_edge, panels, unknowns (orbits of panels under the symmetry
  group), symmetries, capacity, face_centre_density_over_mean, largest_density_over_mean, seconds. The tetrahedron has a fourth
  level (96 cuts) as a check; it is not used in solid_capacities.
- solid_capacities.parquet: solid, stop1_shape, faces, capacity (extrapolated from three levels), capacity_on_the_finest_panels,
  observed_order, volume_radius, surface_radius, mean_curvature_radius, inradius, circumradius, stop1_circumradius,
  capacity_over_volume_radius, capacity_over_surface_radius, capacity_over_mean_curvature_radius, face_centre_density_over_mean.
- half_line.parquet: kernel, w, cells, value_at_the_wall, one_over_sqrt_1_minus_w, value_at_60, one_over_1_minus_w.
- half_line_exponential.parquet: w, x, value, exact, relative_difference.
- toeplitz_wall.parquet: steps, w, size, first_entry, one_over_sqrt_G_times_1_minus_w, G_from_determinants (sizes 400 and 399),
  G_from_the_mean_logarithm, middle_entry, one_over_1_minus_w, closed_form.
- h_function.parquet: w, m, from_the_equation, from_the_factorisation, difference.
- h_moments.parquet: w, integral, expected_integral, first_moment, second_moment, second_over_first, h_at_1,
  one_over_h_at_a_million, sqrt_1_minus_w, last_newton_step, residual_of_the_original_equation, points.
- build_log.json (trapezoid slopes, traces of the Legendre matrices, the tetrahedron check), judge.json.
