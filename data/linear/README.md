# data/linear

Built by `atlas.stop08.build` from matrices of earlier stops.

- smith_normal_forms.parquet: algebra, matrix (Cartan matrix / Gram matrix of the root lattice), smith_diagonal,
  invariant_factors (entries above 1), determinant, product_of_diagonal, stop2_centre.
- plane_matrices.parquet: plane, q, p, points, rank_over_rationals, det_N_Nt (text), det_formula, rank_mod_p, hamada_formula.
- character_determinants.parquet: group, classes, det_squared (text), product_of_centraliser_orders (text).
- cartan_spectra.parquet: algebra, eigenvalues, from_exponents, max_difference, largest_imaginary_part.
- signatures.parquet: group (stop 1), kind, rank, positive, zero, negative, all_labels_3, adjacency_largest_eigenvalue.
- clifford.parquet: squares (negative / positive), n, family_size, sizes_seen_in_61_greedy_runs, exhaustive_family_size
  (n up to 6), smallest_real_module, algebra_dimension, complex_spinor_dimension.
- vector_fields_on_spheres.parquet: N, sphere_dimension, largest_k_with_module_dividing_N, radon_hurwitz_minus_1.
- spin_join.parquet: n, algebra, stop2_spin_dimensions, sum, complex_spinor_dimension.
