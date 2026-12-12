# data/compsci

Built by `atlas.stop50.build`. Edges are the pairs of corners at the shortest distance.

- hulls.parquet (brute-force hull of stop 1's 16 solids): shape, name, corners_on_faces, edges, faces, face_sizes (JSON), euler.
- random_hulls.parquet (Qhull, 400 sets each): region (square, triangle, disk), points, sets, mean_hull_corners, standard_error, variance.
- permutohedron_layers.parquet: shape, objects, corners, layers (corners at each graph distance from corner 0), mean_distance.
- sorting.parquet (every input order): n, method, worst_case, average, information_bound.
- gray_codes.parquet: d, shape, coordinates_are_plus_minus_1, all_corners_once, every_step_one_edge.
- hamiltonian_counts.parquet (undirected, exhaustive): name, shape, corners, hamiltonian_cycles, seconds.
- automorphisms.parquet: shape, name, corners, automorphisms, stop1_group_order, colour_refinement_classes, seconds.
- automorphisms_4d_sweep.parquet (other 4-dimensional shapes up to 600 corners): shape, corners, automorphisms, stop1_group_order, seconds.
- sorting_networks.parquet: n, network, comparators, depth, sorts_all_01_inputs, sorts_all_permutations (n <= 8).
- dedekind.parquet: n, monotone_functions, by_brute_force (n <= 4).
- sensitivity.parquet: n, subset_size, smallest_largest_degree, huang_bound.
- build_log.json (fitted slopes), judge.json.
