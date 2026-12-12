# data/logic

Built by `atlas.stop56.build`.

- sturm.parquet: graph, corners, charpoly (exact integers, highest first, JSON), distinct_real_roots, distinct_positive_roots, squarefree_degree,
  stop41_distinct, numeric_distinct.
- colourings.parquet (my DPLL on the colouring CNF): graph, corners, chromatic, nodes_by_k (JSON), colourings_at_chi.
- busy_beavers.parquet (2 symbols, tree normal form, cap 1,000 steps): states, longest_run, most_ones, halting_leaves, capped_runs.
- ef_games.parquet (linear orders): rounds, m, n, duplicator_wins.
- random_3sat.parquet (40 variables, 100 formulas each): ratio, clauses, share_satisfiable, mean_nodes.
- extension_axiom.parquet (2,000 graphs G(n, 1/2) each): n, failures, share, standard_error, union_bound.
- first_run/: the first judge (L1 failed) and its Sturm table, made with a faulty polynomial division (kept, superseded).
- build_log.json (the 3-SAT half point), judge.json.
