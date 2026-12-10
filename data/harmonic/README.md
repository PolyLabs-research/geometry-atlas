# data/harmonic

Built by `atlas.stop03.build`. Group and algebra names as in data/coxeter and data/lie.

## finite_groups.parquet
One row per finite reflection group with at most 400,000 elements.
- group, rank, order, permuted (what the elements permute), permutation_degree, classes
- values: "whole numbers", "a + b*phi" or "float"
- norm_ok, orthogonal_ok, class_algebra_ok: the certificate (exact unless values = float; then float_error is the largest error)
- eigen_gap, all_classes_self_inverse, indicators_all_plus_one
- degrees, degrees_by_rule (null where no rule), sum_squared_degrees
- fixed_space_counts (elements by dimension of fixed space, 0..rank), solomon_expected
- reflection_classes, reflections, stop1_reflections
- coxeter_class, coxeter_element_order, coxeter_class_size, stop1_coxeter_number
- exterior_power_rows (which character is the k-th exterior power of the reflection representation), crystallographic, seconds

## finite_classes.parquet
group, class (0 = identity), size, element_order, det, fixed_dim, trace, word (generators, numbered from 1,
shortest in the class), length, inverse_class, square_class, is_reflection, is_coxeter.

## finite_irreps.parquet
group, irrep, degree, indicator, is_trivial, is_sign, is_reflection, exterior_power (k, or null).

## finite_characters.parquet
group, irrep, class, value (float), a, b (exact value a + b*phi; b = 0 for whole numbers; null for float tables).

## lie_irreps.parquet
One row per representation with highest weight of level (sum of coordinates) at most 3.
- algebra, weight, level, dimension (text: it can pass 64 bits), dimension_float
- casimir_num, casimir_den, casimir (long roots of squared length 2)
- class_order (order of the weight modulo roots), centre_kernel_order
- groups (labels from data/lie/compact_groups it lives on), n_groups
- self_dual, dual, is_adjoint, is_fundamental
- weights_computed, dim_from_weights, dominant_weights

## lie_weights.parquet
algebra, highest, weight (a dominant weight of that representation), multiplicity, orbit_size, is_zero_weight.

## lie_summary.parquet
One row per algebra: the Casimir of the adjoint, rho squared, the strange-formula value, self-duality,
the group labels and whether they match stop 2, and the count check on allowed classes.

## sphere_harmonics.parquet
sphere_dim, algebra, vector_weight, degree, polynomials, laplacian_rank, lower_degree_polynomials,
harmonic_by_rank, harmonic_by_formula, weyl_dimension, laplace_eigenvalue, casimir_ratio_num, casimir_ratio_den, casimir_ratio_ok.
