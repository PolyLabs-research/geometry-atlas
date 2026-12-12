# Stop 46 report: biology and other natural sciences

2026-12-12. Predictions: docs/stop-46-predictions.md (commit f47617c, before any code). No amendment.
Verdicts: data/biology/judge.json. Sources: docs/sources.md rows 929 to 940.

## Result

6 of 6 held, on the first build, with no change to any tool and no slip to record.

| | Prediction | Result |
|---|---|---|
| B1 | Caspar and Klug's capsids folded onto stop 1's icosahedron; stop 38's grids | held (14 rows) |
| B2 | Vogel's sunflower: nearest neighbours a Fibonacci number apart | held (2,951) |
| B3 | Lotka and Volterra's invariant and period; an epidemic's peak and final size | held (5) |
| B4 | Fixation: Moran exactly, Wright and Fisher against Kimura | held (3) |
| B5 | Murray's law and branching angle by minimising a vessel's cost | held (1) |
| B6 | Phylogenetic trees counted, equal to stop 40's Steiner topologies | held (6) |

What each check is worth. B1 builds each lattice from stop 1's icosahedron, including the six chiral
ones (T = 7, 13, 19, 21, 28, 31), and checks every count and every corner's degree; for k = 0 it reproduces
stop 38's grids. B2 checks all 2,951 seeds. B3 integrates to 1e-13; the invariant drifts by at most 1e-12.
B4 (a) is an exact equality of fractions; (b) agrees with Kimura to 0.3% where 3% was allowed. B5 finds Murray's
ratio and angle by a plain minimisation, to 2e-9 and 4e-6 degrees. B6 builds the trees independently of stop 40's
code and tells them apart by their splits; the counts are equal.

No self-test was run before the build.

## What was built (data/biology/)

- capsids (14), sunflower (3), lotka_volterra (4), trees (6); build_log.json holds the epidemic, the fixation
  chances and the vessel.

## The pieces, in plain terms

Virus shells. Many viruses build their shell from copies of one protein arranged as a geodesic sphere:
take the triangular lattice, cut out a big triangle reaching h steps one way and k after a 60-degree turn,
and fold twenty of them onto an icosahedron. The result always has 12 five-fold places (the pentamers) and
otherwise six-fold ones: 10T + 2 places, holding 60T proteins, for T = h^2 + hk + k^2 = 1, 3, 4, 7, 9, ...
When k = 0 these are stop 38's weather-model grids.

Sunflowers. Place seeds one after another at the golden angle (137.5 degrees) and at distance sqrt n.
Every seed's nearest neighbour is 21, 34, 55, 89 or 144 seeds away: Fibonacci numbers. At 137.3 degrees
that fails for two thirds of the seeds.

Predators and prey. Lotka and Volterra's equations cycle for ever, keeping one quantity fixed; small cycles
take 2 pi, larger ones longer (6.28, 6.38, 6.61, 7.26).

An epidemic with R0 = 2. Infections peak when half the people are still susceptible, at 15.3% infected at
once, and in the end 79.7% have been infected.

A new gene. In a population of 10, a mutant 10% fitter takes over with chance 2357947691/15937424601
= 14.8%, exactly as Moran's formula says. In a population of 100 a neutral mutant takes over 1% of the time; a
mutant 1% fitter 2.28%.

Blood vessels. A vessel that splits evenly in two is cheapest (pumping power plus the blood it holds) when
each daughter's radius is 0.794 of the parent's (Murray's cube law) and the two daughters part at 74.93
degrees. With no difference between thick and thin vessels it would be stop 40's 120 degrees.

Family trees of species. With n species at the tips and no root, there are 1, 3, 15, 105, 945, 10,395
possible trees for n = 3 to 8: the same numbers as stop 40's arrangements of Steiner points, because a
full Steiner topology is exactly such a tree with the extra points as its branchings.

## Joins to earlier stops

- Stop 1's icosahedron; stop 38's geodesic grids; stop 40's Steiner topologies and 120-degree junctions;
  stop 33's Fibonacci and Lucas numbers; stop 25's faces of a solid.

## Not predicted, read from the data

- At 137.6 degrees the nearest neighbours are 13 or 34 apart (all Fibonacci); at 137.3 degrees only 32% are,
  the rest 97 or 118 apart.
- The smallest distance between neighbouring seeds from seed 50 on: 1.673 at the golden angle, 1.099 at 137.3 and 0.974 at 137.6
  degrees: the golden angle keeps seeds farthest apart of the three.
- The epidemic's end leaves 1.8e-17 infected at t = 300.
- Wright and Fisher's exact chance with s = 0.01 is 0.3% below Kimura's approximation.

## Limits

1. Capsids only to T = 31; real capsids also need the right protein contacts.
2. One sunflower model; one set of predator-prey constants; one epidemic.
3. Fixation in two small models; no mutation, no drift of N.
4. Murray's law for one symmetric junction.
5. Not found in a source (rows 930, 939): the lattice's counts as a statement, Murray's angle formula.
   Both are covered by computation.

## Reproduce

    uv run python -m atlas.stop46.build   # about 2 seconds; needs the data of stops 1, 38, 40 and a tool of stop 25
    uv run python -m atlas.stop46.judge
