# data/matter

Built by `atlas.stop45.build`.

- antiferromagnets.parquet (spins on the five solids' corners, every configuration): solid, corners, edges, least_unsatisfied,
  ground_states, dual, perfect_matchings_of_the_dual, distinct_unsatisfied_sets, unsatisfied_edges_cross_a_perfect_matching_of_odd_faces.
- ising_strips.parquet (square lattice, cylinders of width L): K, label, L, log_lambda_over_L, onsager, difference, L2_times_difference.
- voronoi_cells.parquet: lattice (stop 7's names), dim, corners, f_vector, volume, sqrt_stop7_det, compared_with,
  largest_difference_of_scaled_distances.
- crystal_classes.parquet: order, classes.
- heat_capacities.parquet (per atom, over 3k): quantity, value.
- ice.parquet (six-vertex model, all weights 1): L, lambda_to_the_1_over_L, same_from_the_whole_matrix (L <= 8), lieb, relative_excess.
- build_log.json (Kramers and Wannier, the subgroup counts, the crystal classes), judge.json.
