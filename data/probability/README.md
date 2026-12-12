# data/probability

Built by `atlas.stop44.build`.

- walks.parquet (walk to a random neighbour on stop 20's 23 graphs): graph, corners, edges, layers_equitable (distance-regular),
  classes_of_the_equitable_partition, return_time (fraction), hitting_by_distance (JSON {distance: [hitting times to corner 0]}),
  quotient_equals_full_solve (graphs up to 30 corners), commute_equals_2E_times_stop35_resistance (five solids).
- cover_times.parquet: solid, cover_time, at_least, at_most (Matthews).
- ballot.parquet: a, b, orders_with_A_ahead, chance, equals_a_minus_b_over_a_plus_b.
- buffon.parquet (lines 1 apart, a million throws): body, chance_of_meeting_a_line, standard_error, expected.
- mean_widths.parquet (edge 1, a million directions): solid, mean_width, standard_error, twice_stop25_mean_curvature_radius.
- berry_esseen.parquet: die, faces, largest_distance_over_bound_n_1_to_50, sqrt_n_distance_at_50, half_jump_limit.
- polya_urn.parquet: draws, all_equal_to_1_over_n_plus_1.
- spanning_trees.parquet: graph, corners, spanning_trees (exact, as text), from_stop20_eigenvalues, relative_difference.
- reliability.parquet: solid, edges, connected_edge_sets_by_size, chance_connected_at_half, lowest_coefficient.
- percolation.parquet (100,000 trials): solid, p, chance_connected, standard_error.
- build_log.json (Polya's walk, the urn's share), judge.json.
