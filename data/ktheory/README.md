# data/ktheory

Built by `atlas.stop09.build`.

- witt_groups.parquet: q, non_square, minus_one_is_square, representatives_anisotropic, three_variable_forms_all_have_zero,
  binary_anisotropic_forms, binary_anisotropic_all_equivalent, sum_well_defined, table (JSON: how the four classes add),
  orders (JSON), structure.
- k_of_finite_fields.parquet: q, k1_order, k1_generators_stop7, k1_is_cyclic, generator_used, k2_order.
- representation_rings.parquet: group, classes, max_rounding_error, all_non_negative, commutative, associative, trivial_is_unit,
  nonzero_products, largest_multiplicity, adams_rounding_error, adams_most_negative, reflection_adams_values_ok, reflection_adams_ring_ok.
- character_products.parquet: group, i, j, k, multiplicity: character i times character j contains character k that many times
  (i <= j; groups with at most 25 classes; character numbers as in data/harmonic/finite_irreps).
- clifford_modules.parquet: n, module_dimension, relations_hold, volume_squared, volume_is_scalar_on_module, irreducible_modules.
- bott.parquet: k, kind (real / complex), restriction_matrix (JSON), cokernel.
- class_groups.parquet: minus_discriminant, class_number, invariant_factors, cyclic, two_rank, primes_dividing_D,
  closed, associative, identity, inverses, commutative.
