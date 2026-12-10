# data/lie

Built by `atlas.stop02.build`. Convention: A[i][j] = <root i, coroot j>, so A[long][short] = -2 or -3.
Node order: A, B, C, D, F, G as in Bourbaki; E_n as in stop 1 (path 1..n-1, node n joined to node 3).

## cartan.parquet
One row per connected Cartan matrix of finite or affine type.
- name, kind (finite / affine), nodes, matrix (JSON), determinant, symmetries, transpose
- coxeter_group: the row of data/coxeter/groups it maps onto (null for the two affine types with 2 nodes)
- affine only: base (finite type it extends), added (which root, negated, is the new node 0), order (1, 2, 3),
  big_algebra, marks, comarks, added_rep_dim, dim_check, comark_check

## algebras.parquet
One row per simple Lie algebra of rank 1 to 8.
- algebra, rank, dimension, roots, positive_roots, short_roots, long_roots, simply_laced
- highest_root (its coefficients are the marks), highest_short_root, comarks, coxeter_number, dual_coxeter_number
- exponents (from root heights), degrees, det_cartan, centre, diagram_symmetries, transpose
- from stop 1: coxeter_group, weyl_order, stop1_exponents, stop1_reflections
- weyl_order_from_roots, cohomology_degrees, adjoint_dim_by_weyl, cartan (JSON)

## roots.parquet
algebra, i, c1..c8 (coefficients on the simple roots, null past the rank), height, positive, norm2 (shortest = 2), long.

## fundamental_reps.parquet
algebra, node, dimension (Weyl's formula), weyl_orbit (vertices of the stop-1 polytope ringed at that node),
minuscule (the two are equal), stop1_construction.

## compact_groups.parquet
One row per connected compact group with that Lie algebra.
- algebra, label (from memory), dimension, rank, fundamental_group, fundamental_group_order, centre,
  simply_connected, adjoint, subgroups_in_orbit

## real_forms.parquet
One row per non-compact real form = one pair of symmetric spaces.
- algebra, kind (inner / outer), affine_diagram, nodes_removed (0 = the added node)
- fixed ("A1+D6", "D5+T1": the maximal compact subalgebra; T1 = a one-dimensional centre), fixed_parts, centre_dim
- dim_fixed, dim_space (dimension of the symmetric space), hermitian, split, sphere_dim (set for the sphere / hyperbolic space pair)
