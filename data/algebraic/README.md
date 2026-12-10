# data/algebraic

Built by `atlas.stop13.build`.

- elliptic_primes.parquet: p, smooth_curves, classes, classes_expected, largest_trace, hasse_bound, hasse_holds, every_trace_occurs.
- elliptic_traces.parquet: p, trace (t), points (p + 1 - t), curves, classes, minus_discriminant (4p - t^2), kronecker_class_number.
- elliptic_curves.parquet: p, a, b (the curve y^2 = x^3 + ax + b, smooth ones only, p <= 47), points, class (same number = isomorphic over the field).
- elliptic_extensions.parquet: p, a, b, trace, points_over_p_squared, predicted.
- genus2_curves.parquet: p, a, b (y^2 = x^5 + ax + b), points_p, points_p2, points_p3, a1, a2, a2_is_whole, points_p3_from_zeta, weil_bound, weil_holds.
- klein_quartic.parquet: q, characteristic, points, smooth, weil_bound, weil_holds.
- binary_groups.parquet: group_order, classes, character_rounding_error, irrep_dimensions, mckay_matrix (JSON), mckay_rounding_error,
  mckay_symmetric, dimension_vector_is_null, affine_type, in_stop2, equals_stop2_affine_matrix, equals_cycle, stop2_marks, finite_type,
  finite_cartan (JSON), finite_determinant, finite_invariant_factors, stop10_h1, stop8_invariant_factors, group_made_abelian_order,
  molien_coefficients (degrees 0 to 80), molien_rounding_error, invariant_degrees, molien_matches_degrees,
  characters (JSON: rows = representations, columns = classes, each value [real, imaginary]), class_sizes.
- fermat_cubic.parquet: q, points, lines_in_space, lines_on_surface, each_meets, triangles, sixes_of_skew_lines, symmetries, isomorphic_to_q4.
- blow_ups.parquet: points_blown_up, exceptional_classes, roots, simple_root_gram (JSON), stop2_type, equals_stop2_cartan, stop2_roots,
  intersection_numbers_between_classes.
- twenty_seven.parquet: class (a; b1..b6: a lines minus b_i times the i-th exceptional curve), meets (row numbers), line_over_4_elements,
  points_of_that_line (JSON; coordinates are field elements 0, 1, 2, 3 of the field with 4 elements), e6_weight.
- reflexive_polygons.parquet: polygon, boundary_points, sequence (a_i with v_(i-1) + v_(i+1) = a_i v_i), sum_of_sequence, vertices (JSON),
  n_vertices, twice_area, dual_polygon, dual_boundary_points, sum_with_dual, smooth, toric_betti_numbers, canonical_degree, stop5_h_vector.
- toric_coxeter.parquet: group, rank, construction, betti_even_degrees, euler_characteristic, group_order, points_over_2_3_4, identity_holds.
- build_log.json, judge.json.
