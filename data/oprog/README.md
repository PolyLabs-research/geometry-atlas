# data/oprog

Built by `atlas.stop49.build`. Edges are the pairs of corners at the shortest distance (edge 1).

- klee_minty.parquet (exact simplex from the origin): d, rule (dantzig, bland), pivots, distinct_corners_visited, optimum, final_x.
- diameters.parquet (stop 1's stored shapes of dimension 3 to 8, and the hexagon): shape, name, dim, vertices, edges, stop1_edges, facets, diameter,
  hirsch_bound, slack, connected.
- assignment.parquet (n = 3 to 8, 100 random integer cost matrices each): n, instance, lp_value, dual_value, brute_force, hungarian,
  largest_distance_from_0_or_1, lp_is_permutation.
- flows.parquet (unit capacities, corner 0 to a farthest corner): shape, name, dim, vertices, degree, sink, distance, edge_flow, corner_disjoint_paths.
- tours.parquet: shape, name, dim, vertices, method (Held-Karp or cycle along edges), tour, lower_bound, found, search_steps.
- tours_pruned.parquet (amendment 1): shape, name, dim, vertices, found, tour, search_steps, seconds, cycle (corner order, JSON).
- hamiltonian_sweep.parquet, hamiltonian_sweep_pruned.parquet: shape, dim, vertices, found, search_steps.
- vertex_cover.parquet: shape, name, dim, vertices, edges, degree, bipartite, lp_value, ip_value, ip_status, ip_gap.
- build_log.json, judge.json.
