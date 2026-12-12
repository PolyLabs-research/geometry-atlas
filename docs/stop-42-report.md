# Stop 42 report: game theory, economics, finance

2026-12-12. Predictions: docs/stop-42-predictions.md (commit b4d27cf, before any code). No amendment.
Verdicts: data/games/judge.json. Sources: docs/sources.md rows 873 to 885.

## Result

6 of 6 held, on the first build, with no change to any tool and no slip to record.

| | Prediction | Result |
|---|---|---|
| G1 | Hide and seek on the 23 graphs; Morra's value and optimal mixes | held (864 rows) |
| G2 | Equilibria of named games; an odd number for 2,000 random games | held (2,004) |
| G3 | Condorcet's paradox; arcsin(1/3) as Kelvin's angle and the tetrahedron's | held (26) |
| G4 | Shapley and Shubik's power in the Security Council | held (15) |
| G5 | The binomial tree against Black and Scholes | held (2) |
| G6 | Kelly's bet and twice Kelly's | held (4) |

What each check is worth. Exact or nearly: the hide-and-seek values by linear programs from both
sides (1e-9), Morra's interval on a grid that contains 4/7 and 3/5 (1e-12), the Condorcet chances as
fractions over every profile up to 51 voters, the power indices as fractions, put-call parity in the
tree (2e-12). Stated to a tolerance and met with room: the tree's error (0.020 and 0.0020 against 0.05
and 0.005), the sampled Condorcet chance at 1,001 voters (0.00051 from the limit against 0.002), Kelly's
growth (within 0.8 standard errors). Recalled and confirmed in a source afterwards: Guilbaud's limit,
the Security Council's indices, Kelly's example, Wilson's oddness. Recalled and not found in a source:
Morra's interval (the sources found treat other rule sets), which rests on the computation.

No self-test was run before the build.

## What was built (data/games/)

- hide_and_seek (23), morra (841), named_games (4), equilibrium_counts (9), condorcet (26),
  security_council (15), options (2), kelly (4).

## The pieces, in plain terms

Hide and seek. A hider sits at a corner of a polytope's frame, a seeker searches one corner and its
neighbours. Played well, both choose uniformly, and the seeker wins with chance (degree + 1)/corners:
certainly on a simplex, 1/2 on the cube and icosahedron, 1/5 on the dodecahedron, 13/120 on the
600-cell, 1/120 on the 120-cell, 9/256 on the 8-cube.

Morra. Each player shows one or two fingers and guesses the other's number. Whoever alone guesses
right wins the total shown. The game is fair. The only good strategies mix "show one, guess two" with
"show two, guess one", the first between 4/7 and 3/5 of the time; outside that band some reply wins
on average.

Equilibria. The battle of the sexes has three equilibria: two where the pair agree, and one where each
goes to their own choice 2/3 of the time. The prisoner's dilemma and matching pennies have one each,
and Shapley's 3-by-3 game one, with all three moves equally likely. Of 2,000 random games every one had
an odd number of equilibria: 1, 3, 5, 7 for 3-by-3 games, up to 9 for 4-by-4 games.

Voting in a circle. With three candidates and voters ranking at random, a majority can prefer A to B,
B to C and C to A. With 3 voters this happens with chance 1/18, with 51 voters 8.61%, and in the limit
8.774%. The limit is 1/4 - (3/(2 pi)) arcsin(1/3). That angle, 19.47 degrees, is the half-angle of a
ship's wake in stop 37 and 90 degrees less the tetrahedron's dihedral angle.

Voting power. In the Security Council each permanent member is pivotal in 421/2145 = 19.6% of the
orders of voting and each elected member in 4/2145 = 0.19%: about a hundred times less.

Options. With a price of 100, a strike of 100, interest 5% and volatility 20% for a year, Black and
Scholes give a call 10.4506 and a put 5.5735. A binomial tree of 100 steps is 2 cents low, of 1,000
steps 0.2 cents low. Allowing early exercise makes the put worth 6.0896 and leaves the call unchanged.

Betting. Offered even money on a coin that lands heads 60% of the time, staking a fifth of one's
wealth each time grows it by 2.0% per bet in the long run. Staking two fifths, twice Kelly's fraction,
shrinks it. Of 10,000 simulated gamblers after 1,000 bets, 0.08% of the Kelly bettors and 57% of the
double-Kelly bettors had less than they started with.

## Joins to earlier stops

- Stop 20: the corners and edges of the 23 polytope graphs; stop 41's tool rebuilds the graphs.
- Stop 37: Kelvin's wake angle. Stop 1: the tetrahedron's dihedral angle.

## Not predicted, read from the data

- Equilibrium counts of random games: 3 by 3: 730 with one, 253 with three, 13 with five, 4 with seven;
  4 by 4: 569, 355, 58, 16 and 2 with one, three, five, seven and nine.
- Condorcet chances as fractions: 5/72 (5 voters), 875/11664 (7), 65485/839808 (9).
- The American put's early-exercise premium: 0.518 (1,000 steps).
- Share of gamblers poorer after 1,000 bets: none at a tenth staked, 0.08% at a fifth, 6.65% at three
  tenths, 57.5% at two fifths.

## Limits

1. Zero-sum games on graphs whose corners all look alike; no general graphs.
2. Equilibria by support enumeration, which finds all equilibria only of nondegenerate games (random
   games are so with probability 1).
3. Three candidates only; impartial culture only.
4. One weighted vote; one option and one set of market numbers; one bet.
5. Not found in a source (rows 874, 875, 877, 880, 881): the hide-and-seek value, Morra's interval for
   these rules, the named games' counts, the small Condorcet chances, the angle identity. All are
   covered by computation.

## Reproduce

    uv run python -m atlas.stop42.build   # about 40 seconds; needs the data of stops 1, 20, 37 and a tool of stop 41
    uv run python -m atlas.stop42.judge
