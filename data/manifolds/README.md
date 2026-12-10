# data/manifolds

Built by `atlas.stop12.build`.

- census.parquet: class, kind (the same for a class and its mirror image), mirror_class, equals_its_mirror, group_order,
  conjugate_subgroups, group_abelian, group_cyclic, left_factor_order, right_factor_order (sizes of the sets of a's and of b's, with
  signs), label (a label, not computed), cells, H0 to H3, h1_invariant_factors, group_made_abelian, generators_from_cells,
  generators_after_simplifying, relators_after_simplifying, order_by_coset_enumeration, relators_hold_in_group,
  generators_reach_whole_group, lens_n, lens_q (smaller of q and 1/q), lens_q_up_to_mirror, linking_number (mod the order of H1;
  only when H1 is cyclic), linking_class (smallest member up to sign and squares), linking_class_with_sign (up to squares only),
  presentation (JSON; when at most 12 generators), rotations (JSON list of [a, b]: the rotation x -> a x b^-1, quaternions
  numbered as in data/topology/binary_icosahedral).
- surfaces.parquet: surface, source, cells, euler_characteristic, orientable, H1, H2, genus, crosscaps, matches_classification, kind, note.
- products.parquet: product, dimension, vertices, top_simplices, cells, betti, torsion_free, euler_characteristic, intersection_form (JSON; S2xS2 only).
- build_log.json, judge.json.
