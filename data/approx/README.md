# data/approx

Built by `atlas.stop53.build`.

- chebyshev_remez.parquet (x^n by degree n - 1 on [-1, 1]): n, levelled_error, largest_error, iterations, extremes (JSON), largest_extreme_offset.
- bernstein.parquet (abs(x) by degree n, through sqrt t on [0, 1]): n, E_n, largest_error, n_E_n, iterations.
- gibbs.parquet (square wave, odd harmonics up to 2K + 1): K, peak, minus_limit.
- quantizers.parquet: lattice, dim, G_exact_from_cell (stop 1's polytope; none for E8), G_monte_carlo (4 million points), standard_error,
  largest_error_length, expected.
- pade.parquet ([m/n] for e^x, exact): m, n, numerator, denominator (JSON fractions), leading_error, error_at_1 (empty where Q(1) = 0).
- polygons.parquet: n, source (stop 1 shape or formula), p (half perimeter, circumradius 1), q (inradius 1), huygens_minus_pi, ratio_to_leading.
- build_log.json (Gibbs peak and limit, Fejer maximum), judge.json.
