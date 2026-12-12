# data/games

Built by `atlas.stop42.build`.

- hide_and_seek.parquet (the seeker wins on the hider's corner or a neighbour): graph, corners, value, value_from_the_hider, expected,
  largest_departure_of_the_seekers_mix_from_uniform.
- morra.parquet (two-finger Morra; mixing "show 1, guess 2" with weight x and "show 2, guess 1"): x, worst_reply_payoff.
- named_games.parquet: game, equilibria, strategies (JSON [[row mix, column mix], ...]).
- equilibrium_counts.parquet (1,000 random games of each size, normal payoffs): size, equilibria, games.
- condorcet.parquet (three candidates, impartial culture): voters, probability_of_no_winner (exact to 51 voters, sampled at 1,001),
  as_fraction (to 9 voters).
- security_council.parquet: member, weight, index (Shapley-Shubik, as a fraction), as_decimal.
- options.parquet (S = K = 100, r = 0.05, sigma = 0.2, one year): steps, european_call, european_put, american_call, american_put,
  call_less_black_scholes, put_less_black_scholes, parity_error.
- kelly.parquet (even money, p = 0.6; 10,000 gamblers, 1,000 bets): fraction, mean_log_growth_per_bet, standard_error, formula,
  share_of_gamblers_poorer_after_1000_bets.
- build_log.json (Morra's matrix and interval, the Condorcet angles, the Council's total), judge.json.
