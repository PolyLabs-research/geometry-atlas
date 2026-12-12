# data/elasticity

Built by `atlas.stop48.build`. Edges are the pairs of corners at the shortest distance; unit springs, unit masses.

- frames.parquet (bar-and-joint frames on stop 1's shapes, d V <= 2400): shape, name, dim, regular, vertices, edges, stop1_edges, simple,
  rank, mechanisms, self_stresses, maxwell_count, smallest_kept, largest_dropped (singular values over the largest), in_gap.
- breathing.parquet (regular shapes): shape, name, dim, vertices, edges, degree, circumradius (edge 1), stop1_circumradius, breathing_omega2,
  residual, from_stop1, sum_of_omega2, two_E.
- spring_spectra.parquet: shape, name, omega2, multiplicity, spread (eigenvalues grouped within 1e-6).
- lattice_elasticity.parquet (nearest-neighbour springs on stop 7's lattices, its scale): lattice, dim, shell_shape, shell_name, shell_size,
  stop7_kissing, squared_length, integral_inner_products, cell_volume, mu_fit, anisotropy, C11, C12, C44 (cubic lattices only), stop43_strength.
- buckling.parquet (EI = 1, length 1, Hermite elements): case, elements, load.
- elastica.parquet (pinned strut, EI = 1, length 1): alpha_degrees, load, load_over_euler, chord, legendre_load_over_euler, legendre_chord.
- kirsch_hole.parquet (quarter ring 1 to 40, rim traction of sigma_xx = 1, plane stress, nu = 0.3; E6's reading): sector, theta_degrees,
  hoop_at_hole, kirsch, cell_radii, cell_values.
- kirsch_hole_nodes.parquet (amendment 1): node, theta_degrees, hoop_from_displacement, exact_ring, kirsch.
- build_log.json (the elastica's touching ends, Kirsch readings and the exact ring), judge.json.
