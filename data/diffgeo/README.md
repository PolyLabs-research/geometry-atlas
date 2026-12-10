# data/diffgeo

Built by `atlas.stop21.build`. Metrics are minus the Killing form unless said otherwise.

- group_curvature.parquet: algebra, dimension, stop2_dimension, rank_found, stop2_rank, closure_error, ricci_error (from a quarter of the
  metric), scalar_curvature, root_plane_curvatures (JSON [[value, number of planes]]), root_planes, stop2_positive_roots,
  stop2_long_roots, stop2_short_roots, stop2_dual_coxeter_number, one_over_4h, torus_plane_curvature, random_planes_smallest,
  random_planes_largest (200 planes), seconds.
- left_invariant_metrics.parquet: pair (G/K), dimension_of_k, dimension_of_p, killing_ratio_c, killing_ratio_spread, involution_error;
  for the metric t on k and 1 on p at t = 0.5, 2, 3: ricci_on_k_*, ricci_on_p_*, spread_*; other_einstein_values (t other than 1 where
  the two agree), einstein_constant_there, einstein_spread_there, gap_at_1.
- symmetric_spaces.parquet: space, family, n, algebra, dimension_of_k, dimension_of_p, stop2_fixed, stop2_rows_matching,
  bracket_inclusion_error, involution_error, ricci_error (from half the metric, by O'Neill's formula), rank, rank_predicted, algebra_rank,
  stop2_split, largest_curvature, smallest_curvature (by optimisation), flat_plane_curvature, closed_geodesic_length,
  two_pi_over_root_of_largest_curvature, centre_of_k, stop2_centre_dim, stop2_hermitian, complex_structure_error, invariance_error.
- gauss_bonnet.parquet: surface, total_curvature, total_absolute_curvature, absolute_curvature_by_the_first_rule (the faulty value kept
  for the record), area, expected_total, euler_characteristic.
- triangles.parquet: model (sphere / plane / hyperbolic), source (random, or a rank-3 group of stop 1), labels, turn, angle_sum_minus_pi,
  orientation, predicted, group_order, closing_error.
- surface_curvature.parquet: surface (stop 12), triangle, model, turn_round_triangle, faces, turn_times_6_faces_over_2_pi, euler_characteristic.
- hopf_polytopes.parquet: polytope, vertices, axis_order, image_points, vertices_over_each_point, stop1_shape_with_these_distances, stop1_shape_id.
- torus_curves.parquet: p, q, knotted, total_curvature, two_pi_min_p_q, writhe, twist, writhe_plus_twist, linking_with_pushed_copy,
  p_times_q, change_when_samples_are_halved.
- moment_map.parquet: n, statistic, observed, expected, standard_error, z (400,000 samples for each n).
- projective_volumes.parquet: n, pi_to_n_over_n_factorial, stop6_area_of_sphere_over_2_pi, relative_difference.
- closed_geodesics.parquet: class, kind, label, group_order (stop 12), largest_element_order, shortest_closed_geodesic,
  two_pi_over_largest_order, shortest_over_pi, volume, injectivity_radius.
- build_log.json (the Hopf map's checks, the torus's two bands), judge.json.
