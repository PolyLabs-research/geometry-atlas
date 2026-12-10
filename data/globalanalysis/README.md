# data/globalanalysis

Built by `atlas.stop20.build`.

- hodge.parquet: complex, source, cells, zero_eigenvalues (of the Laplace operator on k-chains, k = 0 .. top), betti_expected (stops 10, 12),
  euler_characteristic, supertrace_t_0_1, supertrace_t_1, supertrace_t_10 (alternating sums of the traces of exp(-t Laplace)),
  smallest_positive_eigenvalue, largest_eigenvalue, most_negative_eigenvalue (rounding only).
- graph_spectra.parquet: shape, name, dim, vertices, edges, family, spectrum (JSON [[value, multiplicity]] of degree minus adjacency),
  predicted, matches, distinct_eigenvalues. The 120-cell was not predicted.
- quotient_graph_spectra.parquet: class, kind, label, group_order (stop 12's census), vertices, spectrum_measured, spectrum_by_characters
  (the nine values 12 (1 - chi/chi(1)) with multiplicities from stop 13's character table), character_multiplicity_error, matches,
  six_smallest_discrete, six_smallest_smooth, six_smallest_equal.
- space_form_spectra.parquet: class, kind, mirror_class, label, group_order, left_factor_order, right_factor_order,
  multiplicities_k_0_to_120 (of the eigenvalue k(k + 2)), rounding_error, by_averaging_k_0_to_12 (the same from polynomials in four
  variables), averaging_matches, projection_error, invariant_error, one_sided, molien_matches_k_0_to_80 (stop 13), first_k,
  first_multiplicity, first_eigenvalue, heat_ratio_t_0_0005, heat_ratio_t_0_005, heat_ratio_t_0_05 (1 when the heat trace gives the
  order of the group), eigenvalues_up_to_k_1000, weyl_ratio_k_1000.
- space_form_multiplicities.parquet: class, k, eigenvalue, multiplicity.
- morse_polytopes.parquet: shape, dim, vertices, edges, every_vertex_has_dim_edges, h_vector (stop 5), counts_first_direction (vertices by
  number of lower neighbours), all_five_directions_equal_h, smallest_height_gap.
- geodesics.parquet: sphere_dim, length_over_pi, segments, negative_directions, zero_directions, predicted, gradient,
  smallest_absolute_eigenvalue, directions.
- lefschetz.parquet: shape, name, determinant, fixed_space_dimension, lefschetz_number_from_faces, one_plus_or_minus_determinant,
  euler_characteristic_of_fixed_sphere, elements.
- lefschetz_summary.parquet: shape, name, dim, group, reflections, group_order_stop1, exhaustive, elements_examined, faces, all_three_agree,
  elements_with_lefschetz_0, elements_with_lefschetz_2, without_fixed_point, without_fixed_point_and_rotation, fixed_space_counts,
  stop3_fixed_space_counts, counts_match_stop3.
- morsifications.parquet: singularity, equation, nodes_of_diagram_stop18, perturbations, complex_critical_points, all_non_degenerate (exact),
  real_critical_points_seen, hessian_sign_sums_seen, largest_residual, smallest_imaginary_part_of_a_complex_point.
- critical_points.parquet: singularity, perturbation, c1, c2 (the function is f - c1 x - c2 y), x_re, x_im, y_re, y_im, hessian_re,
  hessian_im, real.
- angle_defects.parquet: shape, name, vertices, smallest_defect, largest_defect, four_pi_over_vertices, total_defect, faces_stop1,
  dual_vertices, dual_total_defect, dual_smallest_defect, dual_largest_defect, dual_different_defects.
- build_log.json, judge.json.
