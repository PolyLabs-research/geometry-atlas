# data/fields

Built by `atlas.stop17.build`.

- galois_groups.parquet: polynomial, coefficients_lowest_first, degree, group (as stated in the predictions), group_order, discriminant,
  discriminant_is_square, group_has_only_even_permutations, primes_used, types_seen, types_in_group, every_type_seen_is_in_group,
  types_of_share_1_percent_all_seen, largest_deviation, irreducible_by_factor_degrees, derived_series (orders), solvable, elements_by_order (JSON).
- factor_types.parquet: polynomial, factor_degrees (e.g. "3+1+1"), primes, frequency, elements_of_group, share_in_group.
- period_polynomials.parquet: p, degree, subgroup_order, coefficients_lowest_first (as text), largest_coefficient, primes_tested, primes_skipped
  (those where the polynomial has a repeated factor, and p itself), factor_degrees_as_predicted, failures.
- cyclotomic_polynomials.parquet: n, degree, euler_phi, smallest_coefficient, largest_coefficient, coefficients_lowest_first,
  primes_where_factor_degrees_differ (n up to 60).
- finite_fields.parquet: p, n, elements, frobenius_order, subfields, divisors_of_n, subfield_sizes.
- finite_field_subfields.parquet: p, n, d, fixed_by_d_th_power_of_frobenius, expected, closed_under_plus_and_times, elements_of_degree_d,
  d_times_irreducibles_of_degree_d.
- polygons.parquet: n, euler_phi, degree, coefficients_lowest_first (the polynomial of 2 cos(2 pi / n)), identity_with_cyclotomic_exact,
  float_residual_at_2cos (not used as a check: see the report), constructible, irreducible_by_factor_degrees, stop1_polygon, stop1_group,
  stop1_crystallographic.
- build_log.json, judge.json.
