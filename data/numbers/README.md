# data/numbers

Built by `atlas.stop07.build`. Lattices are named after stop 2's root systems; a star marks the dual lattice.
Squared lengths are fractions (norm_num / norm_den); roots have squared length 2 (short roots, when there are two lengths).

- lattices.parquet: lattice, from_algebra, kind (root lattice / dual), dim, det_num, det_den, min_norm_num, min_norm_den,
  kissing, density, centre_density, norm_bound, points_within_bound, stop2_roots, stop2_short_roots, stop2_det_cartan.
- lattice_shells.parquet: lattice, norm_num, norm_den, points (number of lattice points at that squared length).
- class_numbers.parquet: minus_discriminant, class_number, reduced_forms (JSON list of (a, b, c)).
- field_generators.parquet: q, kind, generators, euler_phi_of_q_minus_1.
- irreducible_polynomials.parquet: q, degree, counted, necklace_formula.
- reciprocity.parquet: p, q, kind (reciprocity / supplements), ok.
- paley_difference_sets.parquet: p, size, difference_counts, expected, ok.
- singer_difference_sets.parquet: q, modulus, difference_set, size, every_difference_once, shifts_form_projective_plane,
  symmetries, stop5_symmetries.
- partitions.parquet: n, partitions (text), hardy_ramanujan_ratio, ramanujan_progression (5, 7, 11 or 0), divisible_as_ramanujan_says.
- partition_identities.parquet: n, odd_parts, distinct_parts, gaps_of_2, parts_1_4_mod_5, gaps_of_2_no_ones, parts_2_3_mod_5.
- partition_joins.parquet: n, partitions, stop3_classes_of_symmetric_group, stop6_gaussian_coefficient.
- prime_forms.parquet: form, primes_tested, represented, predicted, disagreements.
- prime_races.parquet: x (a power of ten), primes_below_x, class_1_mod_4, class_3_mod_4, class_1_mod_3, class_2_mod_3, mod_5, mod_8.
