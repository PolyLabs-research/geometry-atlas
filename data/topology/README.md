# data/topology

Built by `atlas.stop10.build`.

- binary_icosahedral.parquet: element, a, b, c, d (the quaternion a + bi + cj + dk), order, inverse, products
  (products[j] = the number of the element (this element) times (element j)).
- spherical_spaces.parquet: subgroup_order, conjugate_subgroups, group_label, space_label (labels, not computed), abelian, cyclic,
  element_orders (JSON), elements, cells (vertices, edges, triangles, tetrahedra of the quotient), euler_characteristic,
  H0, H1, H2, H3, h1_invariant_factors, h1_free_rank, subgroup_made_abelian, betti_mod_2 / 3 / 5 (by elimination mod p),
  implied_mod_2 / 3 / 5 (from the whole-number homology), homology_of_the_3_sphere.
- spherical_boundaries.parquet: subgroup_order, k, cell_below, cell, coefficient: the boundary of k-cell `cell` contains
  (k-1)-cell `cell_below` that many times, with sign.
- polytope_surfaces.parquet: shape (as in data/coxeter/shapes), name, dim, surface_dim, f_vector (recomputed), f_vector_matches_stop1,
  betti_mod_2, centrally_symmetric, all_faces_simplices, quotient_cells, quotient_betti_mod_2 (antipodal quotient; empty if not
  symmetric), quotient_homology (whole numbers; only when every face is a simplex), quotient_matches_projective_space, seconds.
- lie_group_betti.parquet: algebra, rank, dimension, sphere_dimensions, matches_stop2_cohomology_degrees, betti, total, top_degree,
  symmetric, b1, b2, b3, euler_characteristic, largest_betti.
- flag_manifolds.parquet: algebra, weyl_group, complex_dimension, real_dimension, betti_even_degrees,
  euler_characteristic, weyl_order, total_is_weyl_order, symmetric, top_is_positive_roots, in_stop5,
  equals_stop5_direct_count.
- grassmannians.parquet: n, k, complex_dimension, betti_even_degrees, equals_gaussian_coefficients, euler_characteristic, binomial,
  symmetric, real_case_mod_2_betti (the same numbers, in degrees 0, 1, 2, ...), computed_mod_2_of_orthoplex_quotient (k = 1, n = 3 to 8).
- build_log.json, judge.json.
