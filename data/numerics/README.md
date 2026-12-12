# data/numerics

Built by `atlas.stop52.build`.

- gauss_legendre.parquet: n, largest_error_up_to_2n_minus_1, error_at_2n.
- sphere_rules.parquet (stop 43's polytopes, corners on the unit sphere, equal weights): polytope, dim, stop43_strength, largest_error_up_to_t,
  largest_error_at_t_plus_1, errors_by_degree (JSON).
- conjugate_gradients.parquet ((L + 0.01 I) x = b, b random): graph, corners, stop41_distinct, distinct_here, residual_at_m_minus_1, residual_at_m,
  residuals (JSON, true relative residuals from step 0), condition.
- orders.parquet (600 digits, f = x^3 - 2x - 5): method, step, order_estimate, log10_next_error.
- interpolation.parquet (Runge's function, 20,001-point grid): nodes, n, max_error.
- lebesgue.parquet (Chebyshev points of the first kind): n, lebesgue_at_1, grid_max, minus_2_over_pi_ln.
- kepler_order.parquet (eccentricity 0.6, one period): method, steps_per_period, position_error.
- kepler_energy.parquet (200 steps per period, 1,000 periods): method, period, largest_energy_error.
- hilbert.parquet (exact): n, inverse_checked (n <= 8), kappa1 (fraction), kappa1_float.
- build_log.json (root, order estimates, basin shares, Chebyshev slope, Hilbert ratio), judge.json, judge_first_run.json.
