# data/analytic

Built by `atlas.stop18.build`.

- singularities.parquet: singularity, equation, kind (simple / other), variables_used, milnor_number, tjurina_number (counted over the whole
  space), milnor_at_origin, tjurina_at_origin, nodes_of_diagram, weights, coxeter_number, weighted_degrees_times_h, stop1_exponents_minus_1,
  degrees_match_exponents (for "other" rows: the numbers at the origin are stable when the cut-off degree is raised).
- bergman.parquet: domain, abs_z, abs_w, kernel (on the diagonal), closed_form, relative_error, J.
- bergman_norms.parquet: domain, a, b, norm_squared_by_formula, norm_squared_by_quadrature, relative_difference (of z^a w^b).
- lattice_theta.parquet: lattice, norm, vectors_stop7, formula.
- class_polynomials.parquet: minus_discriminant, class_number, forms, class_polynomial_highest_first (whole numbers as text),
  distance_from_whole_numbers, whole_number_coefficients, j_if_class_number_1.
- hodge_numbers.parquet: kind, degree, equation, hilbert_function (of the Jacobian ring), genus, h20, h11, euler_characteristic,
  second_equation, second_hilbert_function.
- convergence.parquet: series, abs_z, boundary_estimate_from_degree_400, exact_boundary, error.
- build_log.json, judge.json.
