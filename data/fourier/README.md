# data/fourier

Built by `atlas.stop54.build`. Fourier transform convention: F(xi) = integral of f(x) exp(-2 pi i x.xi) dx.

- theta.parquet (Gram matrices: identity and Cartan matrices; duals by the inverse): lattice, dim, t, theta_L, poisson_side, relative_difference,
  gram_det, min_norm, minimal_vectors, dual_min_norm, dual_minimal_vectors, points_L, points_dual.
- gauss_circle.parquet (1,000 radii in [R, 2R]): R, rms_error, largest_error, mean_error.
- polygon_transforms.parquet (stop 1's polygons, circumradius 1): shape, sides, points, largest_difference (closed form minus quadrature), area,
  ft_near_zero, edge_normal_slope, generic_slope, edge_normal_envelopes, generic_envelopes (JSON, at 100, 1000, 10000).
- polygon_to_disk.parquet: shape, sides, largest_difference_from_disk (at |xi| = 1, 720 directions).
- hermite.parquet: n, eigen_error, dx_dxi.
- gauss_sums.parquet: n, real, imag, relative_difference.
- build_log.json (E8 shells, circle counts, slopes), judge.json.
