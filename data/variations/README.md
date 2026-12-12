# data/variations

Built by `atlas.stop40.build`.

- brachistochrone.parquet (gravity 1, from (0, 0) to (pi, -2)): quantity, value, expected.
- soap_films.parquet (rings of radius 1 at x = -h and h; 401 points): half_gap, least_area_found, waist, outer_catenoid_area,
  outer_catenoid_waist, two_discs.
- zenodorus.parquet: n, area_for_perimeter_1, expected, largest_side_departure_from_1_over_n, four_pi_area, stop31_quotient.
- steiner_trees.parquet (regular n-gons of circumradius 1; the unit cube): points, terminals, topologies, mst, best_full_topology,
  steiner_tree (the smaller of the two), ratio_to_mst, steiner_points_not_collapsed, largest_angle_departure_from_120 (for the tree
  reported), angle_departure_with_the_check_first_written, steiner_points (JSON, of the best full topology).
- surface_paths.parquet (400 points per edge): surface, between, length, expected.
- least_time.parquet (x'' = u, |u| <= 1, 400 steps): x0, v0, least_time_formula, least_time_lp, relative_difference,
  steps_not_at_plus_or_minus_1, changes_of_sign.
- build_log.json (the regulator, with the weight first used; the spider and fly with 200 and 800 points per edge, not judged),
  judge.json.
