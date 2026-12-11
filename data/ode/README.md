# data/ode

Built by `atlas.stop26.build`.

- string_levels.parquet (-u'' + q u = L u on [0, 1], zero end values): potential, n, level, n_squared_pi_squared, difference, zeros_inside.
- gegenbauer_levels.parquet (-(1 - x^2) u'' + d x u'): sphere_dim, degree, eigenvalue, stop6_eigenvalue, difference, largest_imaginary_part.
- interlacing.parquet: sphere_dim, degree (zeros of stop 6's polynomials of this degree and the next), interlace, smallest_gap.
- airy_levels.parquet (-u'' + x u = L u, u(0) = 0): n, level, airy_zero_from_scipy, rule ((3 pi (4n - 1)/8)^(2/3)), rule_relative_error, imaginary_part.
- monodromy.parquet (hypergeometric equation, loops from z = 1/2 round 0 and round 1): exponent_differences, a, b, c,
  eigenvalue_error_at_0, eigenvalue_error_at_1, eigenvalue_error_of_the_product, group_order_up_to_scalars (null if more than 2,000),
  more_than_2000, solid, stop1_reflection_group_order, stop13_binary_order (null where stop 13 lacks the group), determinant_of_M0,
  determinant_of_M1.
- elliptic_monodromy.parquet (a = b = 1/2, c = 1): traces, largest_imaginary_part_of_the_traces, square_of_M0_minus_1,
  square_of_M1_minus_1, M0_minus_1, M1_minus_1, group_order_up_to_scalars.
- mathieu_edges.parquet (u'' + (a - 2 q cos 2t) u = 0): q, edge (a0, b1, a1, b2, a2), a, trace_there, trace_just_below,
  trace_just_above, from_scipy, series_in_q.
- mathieu_stability.parquet: a, q, trace, two_cosh_pi_sqrt_minus_a, stable.
- picard.parquet: equation, step, coefficients (fractions as text, lowest power first), is_the_series_cut_off.
- blow_up.parquet: equation, start, blows_up_at, expected, by_the_linear_equation.
- nonuniqueness.parquet (y' = sqrt|y|): start, value_at_2, formula, other_solution_from_0.
- van_der_pol.parquet (x'' - m (1 - x^2) x' + x = 0): m, method, period, previous_period, amplitude, steps, small_m_formula,
  large_m_formula, seconds.
- stiffness.parquet: m, time, method, steps, period, seconds.
- boundary_layer.parquet (e y'' + y' + y = 0, y(0) = 0, y(1) = 1): eps, largest_difference (exact minus matched), largest_difference_over_eps,
  at_x_over_eps, outer_solution_error_at_0.
- curves.parquet: curve, quantity, value, expected.
- build_log.json (the boundary-value solver's check), judge.json (D2b is the amended clause of D2).
