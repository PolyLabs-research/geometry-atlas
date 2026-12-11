# data/gentopology

Built by `atlas.stop32.build`. A topology on the points 0 .. n-1 is given by its preorder: i below j when every open
set holding i holds j; the open sets are the sets closed upwards.

- topology_counts.parquet: n, topologies, T0, connected, every_open_set_closed, points_closed, up_to_relabelling,
  T0_up_to_relabelling (n <= 5), as_families_of_subsets, families_are_the_up_sets (n <= 4).
- open_set_counts.parquet: n, open_sets, topologies.
- small_topologies.parquet (every topology on up to 5 points, up to relabelling): n, class, labelled_topologies,
  relations_i_below_j (JSON), open_sets, T0, connected, every_open_set_closed, discrete, indiscrete,
  largest_kuratowski_number, points_after_merging_indistinguishable_points, points_of_the_core (after Stong's rule),
  betti_mod_2_of_the_chains.
- kuratowski.parquet: n, topologies, subsets_checked, largest_number_of_sets, pairs_reaching_it (topology, subset),
  topologies_with_a_14_set, never_above_14, closing_a_seventh_time_gives_the_third_set, distribution (JSON {sets: pairs}).
- kuratowski_line.parquet (the subset (0,1) + (1,2) + {3} + rationals of [4,5] of the line): word (k = closure,
  c = complement, read from the right), set, pieces (JSON).
- kuratowski_seven_points.parquet (the shapes of 7-point spaces with a 14-set): points, labelled_topologies, T0, connected,
  open_sets, relations_i_below_j, subsets_giving_14_sets, one_such_subset.
- polytope_spaces.parquet (one point per face of the boundary): shape, name, dim, points, sum_of_stop10_f_vector, T0,
  connected, points_removable_by_stongs_rule, points_left_when_the_body_is_added, open_sets (empty for the 24-cell: not
  reached), betti_mod_2_of_the_chains, stop10_betti_mod_2.
- small_models.parquet: n, labelled_T0_topologies, with_first_betti_number_above_0, shapes_with_first_betti_number_above_0,
  with_second_betti_number_above_0, shapes_with_second_betti_number_above_0, all_three_layers_of_two.
- cantor_two_adic.parquet (pairs of 0 .. 1023 whose difference is divisible by 2^k and not 2^(k+1)): k, pairs,
  smallest_distance_times_3_to_the_k, largest_distance_times_3_to_the_k, all_strictly_between_one_third_and_1.
- cantor_square.parquet: k, intervals_of_step_2k, different_pairs_of_intervals_of_step_k, smallest_ / largest_ratio_of_
  squared_distance_to_distance (step 10 only).
- staircase_ends.parquet: n, ends, values_hit, fractions_k_over_2_to_the_n, inner_ones_hit_twice,
  the_two_outer_ones_hit_once, left_ends_go_to_their_number.
- hilbert_orders.parquet: order, cells, different_cells_visited, every_step_to_a_cell_sharing_a_side, starts_at, ends_at,
  largest_squared_distance_over_steps (orders 1 to 6), reached_between_cells.
- hilbert_points.parquet: t, x, y (exact fractions, as text).
- gluings_by_genus.parquet: n, sides, two_sided_gluings, by_genus.
- gluings_all.parquet (n <= 5, both directions for each pair): n, sides, surface (named as in data/manifolds/surfaces),
  words, kind_in_stop12.
- polygon_gluings.parquet (stop 1's regular 2n-gons): n, sides, stop1_shape, translations_carry_sides_to_opposite_sides,
  corner_classes, angle_sums_over_pi, euler_characteristic, surface, genus, half_turn_carries_corners_to_opposite_corners,
  half_turn_corner_classes, half_turn_surface.
- hausdorff.parquet (circumradius 1): shape, stop1_shape, round_body, distance_from_support_functions, distance_from_points.
- hausdorff_pairs.parquet: A, B, distance_from_support_functions, distance_from_corners.
- spaces_and_properties.parquet: space, matching ("by name", or "by definition (amendment 1)" for the closed long ray),
  pibase_space, pibase_name, property, pibase_property, from_memory, pibase, pibase_source ("stated" or the theorem that
  gave it), agree.
- build_log.json, judge.json.
