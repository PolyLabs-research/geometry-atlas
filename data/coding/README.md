# data/coding

Built by `atlas.stop51.build`. Codewords are integers whose bits are the coordinates.

- hamming.parquet (r = 2, 3, 4): n, words, minimum_distance, perfect, weights (JSON).
- golay.parquet: code ([23,12,7] from g(x) = 1 + x^2 + x^4 + x^5 + x^6 + x^10 + x^11; [24,12,8] with a parity bit), words, minimum_distance, weights.
- perfect_parameters.parquet (2 <= t <= 10, 2t + 1 < n <= 1000): n, t, ball_volume, log2.
- channels.parquet (Blahut-Arimoto): channel (symmetric, erasure, Z), parameter, capacity, p_input_1, bound_gap.
- hamming_block_error.parquet ([7,4] with syndrome decoding, all 128 patterns): p, block_error.
- lovasz_theta.parquet: graph, corners, theta (Brent, I6), best_x, theta_ternary (amendment 1), independence.
- build_log.json (extended Hamming weights, Fano plane and relabelling, code symmetries, Golay checks, Construction A shells and inner products,
  stop 1's 8d-0011 inner products, the pentagon's strong square), judge.json.
