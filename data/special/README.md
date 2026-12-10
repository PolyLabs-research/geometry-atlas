# data/special

Built by `atlas.stop06.build`. Polynomial coefficients are listed lowest power first.

- gaussian_binomials.parquet: n, k, coefficients (in q), box_partition_counts, symmetric, unimodal, value_at_1, binomial.
- subspace_counts.parquet: q, n, k, counted (by building every subspace), gaussian_at_q.
- q_identities.parquet: identity, m, n, k, ok.
- cyclic_sieving.parquet: n, k, d, value_real, value_imag (the polynomial at e^(2 pi i / d)), fixed_subsets.
- matrix_groups.parquet: q, n, order_from_q_factorial, order_by_product, order_by_counting (null when too many matrices).
- q_factorials.parquet: n, q_factorial, stop5_length_counts.
- geometry_join.parquet: geometry, symmetries_stop5, symmetries_from_q_factorial, points_stop5, points_gaussian, lines_stop5, lines_gaussian.
- gegenbauer.parquet: sphere_dim, degree, coefficients (fractions as text), hypergeometric_ok, equation_ok, eigenvalue,
  norm_num, norm_den, harmonics, harmonics_stop4, harmonics_stop3, norm_is_one_over_harmonics, orthogonal_to_lower, classical_form_ok.
- sphere_constants.parquet: n, area_of_unit_n_sphere, volume_of_unit_ball_in_dimension_n, area_ratio_to_previous, one_over_stop4_constant.
