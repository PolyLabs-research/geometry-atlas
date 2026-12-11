# data/functional

Built by `atlas.stop29.build`.

- polar_bodies.parquet (stop 1's 23 regular polytopes, centred): shape, name, dim, kind, corners, stop1_f_vector, corners_of_the_polar,
  bipolar_error, centrally_symmetric, volume, volume_of_the_polar, volume_product, four_to_the_d_over_d_factorial, simplex_value,
  square_of_stop6_ball_volume, circumradius, inradius, circumradius_over_inradius, facets_through_a_corner, the_same_at_every_corner, seconds.
- khinchin.parquet: case, value (mean of |sum of +-a_i| over all sign choices), expected.
- cube_slices.parquet (unit cube, slice through the centre perpendicular to the direction): dimension, direction, volume, expected.
- random_slices.parquet: dimension, directions, smallest_volume, largest_volume, mean_volume.
- string_constants.parquet: condition, largest_ratio_of_norms (of u to u'), expected, from_stop24.
- sup_constants.parquet (u = 0 at both ends): x, tent_function_value_over_norm_of_derivative, sqrt_x_times_1_minus_x,
  sqrt_of_stop24_kernel_on_the_diagonal, largest_ratio_among_10000_sine_series.
- h1_kernel.parquet (norm^2 = integral of u^2 + u'^2): x, squared_constant, expected (cosh x cosh(1 - x)/sinh 1),
  with_one_polynomial_basis_first_used (not converged inside the interval).
- frames.parquet: shape, name, dim, corners, largest_error_of_frame_operator_over_N_R2_over_d, sum_of_squared_inner_products, N2_R4_over_d.
- lines.parquet: name, dim, lines_or_vectors, from, distinct_values_of_cos, largest_cos, welch_bound, equiangular. (The 120-cell and
  the 8-cube are left out: more than 120 lines.)
- hilbert_determinants.parquet: size, determinant (a fraction, as text).
- muntz_distances.parquet: power, span_of_powers, squared_distance_from_gram_determinants, squared_distance_from_the_product, equal, distance.
- fourier_lebesgue.parquet: n, fourier_lebesgue_constant, minus_4_over_pi_squared_log_2n_plus_1, fejer_constant.
- interpolation_lebesgue.parquet (on [-1, 1]): points, nodes, lebesgue_constant, where, largest_error_on_the_runge_function.
- build_log.json (stop 22's frame potentials, the sine series, the three methods for the kernel), judge.json.
