# Stop 42: game theory, economics, finance. Predictions

Written 2026-12-12 before any stop-42 code existed. Expected numbers: data/expected/stop-42.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 42 had been
computed. Tables read in full and used here: stop 20's graph_spectra (corners and edges of the 23
polytopes), stop 37's water_waves (Kelvin's angle), stop 1's tetrahedron.

## What will be built

1. Zero-sum games: hide and seek on the polytopes' graphs; Morra.
2. Nash equilibria of small bimatrix games by support enumeration.
3. Condorcet's paradox with three candidates.
4. Shapley and Shubik's power in the Security Council.
5. Options by Cox, Ross and Rubinstein's tree against Black and Scholes.
6. Kelly's bet.

## Predictions

- G1. (a) Hide and seek on a graph: the hider picks a corner, the seeker a corner, and the seeker wins 1 if the
  hider is at his corner or next to it. On each of stop 20's 23 graphs (all of whose corners look alike) the
  value, by linear programming, is (degree + 1)/corners exactly (to 1e-9), both sides playing uniformly:
  1 (tetrahedron), 5/6 (octahedron), 1/2 (cube), 1/2 (icosahedron), 1/5 (dodecahedron), 1 (5-cell), ... (b) Two-finger Morra (each shows one or two fingers and
  guesses the other's number; whoever alone guesses right wins the total shown): value 0; a strategy mixing
  "show 1, guess 2" with weight x and "show 2, guess 1" with 1 - x is optimal exactly for 4/7 <= x <= 3/5 (recalled;
  checked against every pure reply on a grid of x, to 1e-12).
- G2. Equilibria by enumerating supports. (a) Battle of the sexes (payoffs (2, 1), (0, 0) / (0, 0), (1, 2)): three
  equilibria, the mixed one with weights (2/3, 1/3) and (1/3, 2/3). Prisoner's dilemma: one. Matching pennies:
  one, mixed half and half. Shapley's 3 by 3 game: one, both uniform. (b) For 1,000 random 3 by 3 and 1,000 random
  4 by 4 games (payoffs normal) every game has an odd number of equilibria (Wilson).
- G3. Three candidates, n voters each ranking them uniformly at random (6 orders). (a) The chance that no
  candidate beats both others by majority is 1/18 for n = 3 (exact count), increases with odd n up to 51 (exact
  counts over all profiles) and stays below the limit 1/4 - (3/(2 pi)) arcsin(1/3) = 0.087740 (Guilbaud;
  recalled); by sampling at n = 1,001 it is within 0.002 of the limit. (b) arcsin(1/3) = 19.471221 degrees
  is stop 37's Kelvin wake angle (19.471221; to 1e-9) and 90 degrees less the dihedral angle of stop 1's
  tetrahedron (to 1e-9).
- G4. The Security Council: 5 permanent members with weight 7, 10 elected with weight 1, quota 39. Shapley and
  Shubik's index, by counting the orders in which each member is pivotal: 421/2145 for each permanent member and
  4/2145 for each elected one, exactly (recalled).
- G5. A call and a put, S = K = 100, r = 0.05, sigma = 0.2, one year. (a) Black and Scholes: call 10.450584, put
  5.573526. (b) Cox, Ross and Rubinstein's tree with N steps: within 0.05 at N = 100 and 0.005 at N = 1,000 of these,
  for both; put-call parity holds in the tree to 1e-10; the American call equals the European (no dividends; to
  1e-10) and the American put is worth more than the European.
- G6. An even-money bet won with probability 0.6. (a) Kelly's fraction is 0.2, with growth rate
  0.6 ln 1.2 + 0.4 ln 0.8 = 0.020136 per bet; betting 0.4 gives -0.002447, below 0. (b) Over 10,000 simulated
  gamblers making 1,000 bets, the mean of log wealth per bet is within 4 standard errors of these.

## Borrowed theorems

Von Neumann's minimax; Nash; Wilson's oddness theorem; Condorcet, Guilbaud; Shapley and Shubik; Black,
Scholes and Merton; Cox, Ross and Rubinstein; Kelly.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
