# data/operators

Built by `atlas.stop24.build`. Graph matrices are Laplace matrices (degree minus adjacency) of the vertex graphs of stop 20.

- spectral_projections.parquet: shape, name, vertices, distinct_eigenvalues_stop20, degree_of_minimal_polynomial (exact, from the first
  vertex), largest_degree_from_three_random_vectors, coefficients_are_whole_numbers, polynomial_of_the_matrix_is_zero_modulo_3_primes,
  minimal_polynomial (JSON list of whole numbers as strings, lowest power first), stop20_eigenvalues_are_its_roots_to (one exact Newton
  step), method (double precision on whole matrices, or 70-digit arithmetic on columns for the 120-cell), eigen_equation_error,
  idempotent_error, symmetry_error, orthogonality_error, sum_minus_identity, traces, multiplicities_stop20, exponential_error
  (exp(-0.3 L)), resolvent_error ((L + 1)^-1), square_root_error.
- group_idempotents.parquet (the 600-cell as 120 quaternions): character_degree, eigenvalue, eigenvalue_stop20, rank,
  largest_difference (projection minus (chi(1)/120) chi(x^-1 y), stop 13's characters).
- heat_semigroup.parquet (600-cell): t, smallest_entry, row_sum_error, distance_from_projection_on_constants, exp_minus_gap_t.
- product_formulas.parquet (icosahedron, edges split in two halves): steps, alternating_error, symmetric_error.
- volterra_singular_values.parquet: k, singular_value, predicted (2/((2k - 1) pi)). Matrix in 400 Legendre functions.
- volterra_powers.parquet: k, norm (of V^k), k_factorial_times_norm, hilbert_schmidt_value (sqrt(k/(2(2k - 1)))), k_th_root_of_norm.
- green_eigenvalues.parquet: n, eigenvalue, predicted (1/(n^2 pi^2)).
- green_traces.parquet: power, trace_by_integrating_the_kernel, expected, stop19_zeta_over_power_of_pi.
- toeplitz_sections.parquet: symbol, kind (polynomial of stop 19, or prescribed winding number), size, zeros_inside_stop19,
  zeros_on_circle_stop19, winding_number_stop19, singular_values_below_1e_8 (of the largest), next_singular_value_over_largest,
  smallest_over_largest, smallest_at_250_over_smallest_at_1000. Entry (j, k) of the matrix is the coefficient of z^(j-k).
- shift.parquet: c, size, log_smallest_singular_value (of J - c), size_times_log_c, largest_eigenvalue_of_the_shift.
- real_symbols.parquet: symbol, size, smallest_eigenvalue, largest_eigenvalue, symbol_minimum, symbol_maximum, gap_to_maximum,
  gap_to_minimum.
- szego_determinants.parquet: n, determinant (Toeplitz matrix of exp(z + 1/z)), e.
- gessel.parquet: n (size of the determinant), N, coefficient_times_N_factorial_squared (of c^(2N), exact, as a string),
  sum_of_squared_hook_numbers_stop3 (diagrams with N boxes and at most n rows), equal, odd_coefficient_is_zero.
- numerical_ranges.parquet: matrix, size, support_function_error (360 directions), area, expected_area, stop1_polygon_area, radius,
  expected_radius (cos(pi/(n + 1))).
- jacobi_perturbations.parquet: b (added at the first diagonal place), size, eigenvalues_outside ([-2, 2]), the_one_outside,
  b_plus_1_over_b, interlacing.
- gegenbauer_jacobi.parquet: sphere_dim, degree, largest_difference (eigenvalues minus stop 6's zeros), largest_zero.
- gauss_map.parquet: k, eigenvalue (matrix on 60 powers of (x - 1), entries from zeta values to 80 digits), imaginary_part,
  by_collocation (40 Chebyshev points; its fifth value 0.0211 is false, see the report).
- build_log.json, judge.json.
