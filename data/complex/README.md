# data/complex

Built by `atlas.stop19.build`.

- polygon_maps.parquet: n, corner_distance_formula (Gamma(1/n) Gamma(1 - 2/n) / (n Gamma(1 - 1/n))), corner_distance_by_quadrature,
  largest_deviation_from_straight (of the image of the unit circle, relative to the size), side_of_image, stop1_shape,
  stop1_circumradius_for_unit_side, side_times_stop1_circumradius (equals the corner distance), conformal_radius_of_unit_polygon
  (1 / corner distance: the polygon with corners at distance 1), sample_value_real, sample_value_imag (the map at one inner point).
- polynomial_zeros.parquet: polynomial, degree, stop17_group (empty for Lehmer's polynomial), zeros_inside_unit_circle,
  zeros_on_unit_circle, winding_number_radius_1 (empty when zeros lie on the circle), winding_number_radius_0_99,
  winding_number_radius_1_01, zeros_inside_radius_1_01, zeros_inside_radius_0_99, critical_points_in_hull, largest_hull_slack,
  mahler_measure, largest_zero_modulus.
- zeta_values.parquet: s, zeta, expected, relative_error (five special values; the last row is the worst relative error of the
  functional equation at 20 random points).
- zeta_zeros.parquet: k, height (the 649 zeros on the critical line up to height 1,000).
- explicit_formula.parquet: x, primes_used, from_primes (the integral of the Chebyshev function up to x), formula_with_zeros,
  formula_without_zeros, relative_error_with_zeros, relative_error_without_zeros, zeros_used.
- riemann_surfaces.parquet: equation, sheets, finite_branch_points, cycle_types (of the permutation at each finite branch point),
  cycle_type_at_infinity, total_ramification, genus, genus_is_whole, group_order, connected, base_point.
- build_log.json (with the 200-point diagnostic of the functional equation), judge.json.

The primes come from Michael's table of primes (read-only, primes up to 100,000); they are not copied here.
