# data/summability

Built by `atlas.stop04.build` (and `atlas.stop04.critical_extend`). Floating point. The n-sphere has its
surface measure scaled to total mass 1; delta is the order of Cesaro averaging (0 = plain partial sums).

- kernels.parquet: sphere_dim, delta, N, l1_norm, kernel_at_zero, min_over_max (smallest value of the kernel
  divided by its value at zero), mass. kernels_critical_extended.parquet: the same norm at N = 1024, 2048, critical index only.
- fits.parquet: sphere_dim, delta, critical_index, side (below / at / above), fitted_exponent (N = 64 to 512),
  predicted_exponent, norms, doubling_increments.
- cap_centre.parquet: sphere_dim, N, partial_sum_at_centre, partial_sum_at_antipode, for the indicator of a cap of radius pi/3.
- cap_summary.parquet: per sphere: window_starts, centre_amplitudes, centre_exponent, antipode_amplitudes,
  antipode_exponent, gibbs_N, gibbs_max, cesaro_order_n_max, cesaro_order_n_min.
- heat.parquet: sphere_dim, t, min_over_max, mass.
- harmonic_dimensions_used.parquet: sphere_dim, degree, harmonics.
- judge.json, judge_amendment1.json: verdicts.
