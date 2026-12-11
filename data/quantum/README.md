# data/quantum

Built by `atlas.stop22.build`.

- spins.parquet: spin, dimension, commutator_error, j_times_j_plus_1, casimir_error, stop3_casimir, twice_equals_stop3.
- clebsch_gordan.parquet: j1, j2, dimension, total_spins_found (JSON [[J, multiplicity]]), as_predicted.
- su3_products.parquet: product, dimension, casimir_multiplicities (JSON [[value, multiplicity]], stop 3's scale),
  stop3_dimensions_at_these_values, multiplicity_is_a_sum_of_stop3_dimensions.
- clifford.parquet: algebra, generators, anticommutation_error, real_span, real_commutant, real_module_dimension, stop15_span,
  stop15_commutant, stop15_module_dimension.
- radial_levels.parquet: potential, l, radial_number, shell, energy, expected, mean_potential, imaginary_part.
- shells.parquet: system, shell, angular_momenta, dimension, largest_error, joined_table, joined_dimension, joined_eigenvalue.
- so4_shells.parquet: n, dimension, angular_momenta_found, each_l_below_n_once, L_dot_M, L2_plus_M2_minus_n2_plus_1,
  stop20_eigenvalue_at_degree_n_minus_1, stop20_multiplicity.
- bell.parquet: test, assignments, largest_classical_value, quantum_value, largest_eigenvalue_seen, tsirelson_bound,
  assignments_matching_quantum_values, note.
- pauli_geometry.parquet: qubits, operators, triples_a_b_ab, triples_are_stop5_lines_of_PG_3_2, commuting_triples,
  commuting_triples_through_each, largest_commuting_sets, sets_through_each, magic_squares,
  squares_with_an_odd_number_of_minus_signs, splits_into_commuting_triples, unbiasedness_error, maps_preserving_commutation,
  the_same_by_trying_all_matrices, stop1_group, stop1_order.
- pauli_lines_2_qubits.parquet: operators (three vectors x * 4 + z), commuting, product_sign.
- codes.parquet: code, qubits, generators, generators_commute, group_size, code_space_dimension, projector_error, group_weights,
  commuting_weights (JSON {weight: number}), distance, operators_of_that_weight, one_qubit_errors, different_syndromes, zero_syndromes,
  weight_3_operators_of_X_alone, these_are_the_fano_lines.
- designs.parquet: states, dimension, number, frame_potentials_t_1_to_7 (averages of |<a|b>|^(2t)), design_values_t_1_to_7, strength, extra.
- build_log.json (spin rotations, Bloch and Hopf, counts of stabiliser states), judge.json.
