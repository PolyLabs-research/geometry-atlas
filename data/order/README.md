# data/order

Built by `atlas.stop57.build`.

- face_lattices.parquet (faces = intersections of facets, with the empty face and the whole): shape, name, dim, faces_by_rank, stop1_f_vector,
  intervals_checked, intervals_not_eulerian.
- weak_order.parquet (inversion sets): n, elements, covers, lattice, mobius_is_parabolic_rule, nonzero_mobius_from_identity.
- boolean_width.parquet: n, width (by maximum matching), sperner.
- young.parquet: n, partitions, chains_equal_hooks, sum_of_squares, largest_chain_count.
- tamari.parquet (bracketings and right rotations): n, elements, intervals, lattice.
- first_run/: the first judge (O1 failed) and its face-lattice table, made with rounded planes (kept, superseded).
- build_log.json (Farey lengths, neighbour and Ford checks), judge.json.
