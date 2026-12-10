# data/nonassociative

Built by `atlas.stop16.build`.

- classical_lie_algebras.parquet: algebra, matrices, dimension, stop2_dimension, diagonal_part, stop2_rank, roots, stop2_roots,
  cartan_equals_stop2, brackets_exact_in_basis, jacobi_checked_on_all_triples (algebras of dimension at most 60), killing_over_trace,
  killing_is_that_multiple, predicted_multiple, stop2_dual_coxeter_number, killing_nondegenerate, nonzero_structure_constants.
- lattice_lie_algebras.parquet: algebra, dimension, stop2_dimension, bracket_antisymmetric, jacobi_triples_checked, all_unordered_triples,
  jacobi_holds, killing_on_diagonal_part (JSON), killing_factor, killing_is_factor_times_cartan, twice_stop2_dual_coxeter_number,
  killing_root_with_opposite, nonzero_for_every_root, other_pairs_sampled, other_pairs_nonzero.
- structure_constants.parquet: algebra, i, j, k, coefficient: [b_i, b_j] contains coefficient times b_k (i < j). Bases: for the classical
  algebras as produced by atlas.nonassoc.classical_basis (diagonal matrices first); for E6, E7, E8 the diagonal part h_1..h_n, then one
  element per root in the order of atlas.lie.roots.
- octonions.parquet: one row of checks. octonion_table.parquet: i, j, k, sign: e_i e_j = sign e_k (e_0 = 1).
- integral_octonions.parquet: lattice, kirmse, words_of_weight_4 (JSON: the sets of four coordinates on which halves are allowed),
  closed_under_multiplication, elements_of_norm_one, root_system_is_e8.
- jordan_algebras.parquet: over, dimension, commutative, identity_element, jordan_identity_on_samples, samples_where_associativity_fails,
  derivations, derivations_rank, derivations_killing_negative, derivations_closure_error, derivations_commuting_matrices,
  derivations_stop2_candidates, derivations_candidates_with_module, with_multiplications, with_multiplications_rank,
  with_multiplications_killing (positive, negative, zero), with_multiplications_closure_error, with_multiplications_commuting_matrices,
  with_multiplications_stop2_candidates, with_multiplications_candidates_with_module, smallest_kept_singular_ratio, largest_dropped_singular_ratio.
- build_log.json, judge.json.
