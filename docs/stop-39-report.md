# Stop 39 report: astronomy and astrophysics

2026-12-12. Predictions: docs/stop-39-predictions.md (commit 298e486, before any code). No amendment.
Verdicts: data/astro/judge.json. Sources: docs/sources.md rows 822 to 844.

## Result

6 of 6 held. No prediction was changed after it was committed.

| | Prediction | Result |
|---|---|---|
| A1 | Kepler's equation by Newton and by Bessel; Kapteyn's bound; Laplace's limit | held (310 rows) |
| A2 | The Lane-Emden equation: zeros, density ratios, n = 5, energies, Chandrasekhar's mass | held (8) |
| A3 | Stop 28's L1 again; Roche lobes against Eggleton; Hill's sphere | held (10) |
| A4 | Kepler's nested solids against the planets; his third law | held (131) |
| A5 | Black-body light; the Sun's temperature | held (7) |
| A6 | The equation of time | held (8) |

Slips of mine, on the record (imprecision 32). None changed a verdict.

a. Before committing. My first prediction script computed Laplace's limit from the wrong formula: it
   used the factor that governs Bessel's series, with sqrt(1 - e^2), which never reaches 1, and so
   printed 0.8, the end of its search interval. I read the output before committing (the rule I set
   after stop 35) and rewrote the clause: Laplace's limit belongs to the power series in e. It is where
   the solution has its nearest complex singularity, at M = pi/2, where E = pi/2 + iy with y = coth y.
   Nothing had been committed or computed for the stop.
b. In the build. Three faults: Planck's integral overflowed; a Newton stopping test was set below
   rounding; and the check of Kapteyn's bound divided by q(e)^n, which underflows for small e. So that
   check covers n only up to 334 for e = 0.1 and 725 for e = 0.3, where the prediction says 1,000. For
   e = 0.6 and 0.9 it covers all 1,000.
c. A recalled value. I gave the equation of time's extremes as +16.4 and -14.2 minutes. Wikipedia has
   16 min 33 s and 14 min 6 s, so my values were 0.15 and 0.1 minutes off. My model gives 16.42 and
   -14.25. All are within my stated 0.3 minutes, but my model is 0.13 to 0.15 minutes from the source,
   and I have not found why.

What each check is worth. Strong and independent: Bessel's series against Newton's method (4e-15);
Laplace's limit found as a singularity by complex Newton and continuation (to 1e-16 of the recalled
constant); the polytropes' energies -3/(5 - n) from a separate integral (to 2e-11); stop 28's L1, L2
and L3 found again (to 2e-16); the Roche lobes by integrating rays (two resolutions agree to 2e-6)
against Eggleton's fit. Recalled numbers met: Lane and Emden's zeros and omegas (to 6e-6), Laplace's
limit, Planck's peaks, the planets' distances and periods. A reasoned prediction that could have
failed and held: Kepler's order is among the best four of 120, tied. Arithmetic: Chandrasekhar's mass
from the formula, the Sun's temperature, a^3/T^2.

No self-test was run before the build.

## What was built (data/astro/)

- kepler_equation (5), laplace_branch (305).
- polytropes (6).
- roche_lobes (5), hill (4).
- kepler_solids (5), kepler_orders (120), third_law (6).
- light (7), equation_of_time (8).

## The pieces, in plain terms

Where a planet is. Kepler's equation M = E - e sin E links time (M) to position (E). Newton's method
solves it in 4 to 8 steps for eccentricities 0.1 to 0.99. Bessel's series of sines solves it too, for
every orbit, because its terms shrink at least like q(e)^n with q below 1 (0.14, 0.40, 0.74, 0.97 for
e = 0.1, 0.3, 0.6, 0.9). The plain power series in e fails beyond e = 0.66274: there the answer, seen
as a function of a complex e, has its nearest singularity, at M = pi/2. Away from pi/2 the singularity
on that branch moves out (0.68 at M = 1.07, 0.93 at M = 0.05).

Stars as polytropes. A ball of gas whose pressure goes as a power of density has the Lane-Emden
profile. Its edge lies at 2.449 (n = 0), pi (n = 1), 3.654 (n = 1.5), 4.353 (n = 2), 6.897 (n = 3),
14.972 (n = 4) in the natural unit. Its centre is 1, 3.29, 5.99, 11.40, 54.18, 622.4 times as dense as
its mean. Its gravitational energy is -3/(5 - n) G M^2/R. For n = 5 the ball has no edge but finite
mass. A white dwarf of fully relativistic electrons is the n = 3 case, and its mass is fixed: 1.4563
solar masses with today's constants (the textbook 1.44 uses older ones).

Two stars. Round each of two stars in orbit, the region whose matter stays with it is bounded by the
level surface through the balance point L1. Its volume, as the radius of a sphere, is 0.2054, 0.2803,
0.3799, 0.4785, 0.5803 of the separation for mass ratios 0.1 to 10. Eggleton's formula is within
0.65% of these. For a small companion the balance points lie at its Hill radius (mu/3)^(1/3), less and
more a third of its square.

Kepler's solids. Kepler fitted the five regular solids between the six planets' spheres. A solid's
inner sphere over its outer is 1/3 (tetrahedron), 0.577 (cube, octahedron) and 0.795 (dodecahedron,
icosahedron). The planets' neighbouring ratios are 0.546, 0.293, 0.656, 0.723, 0.535 from Saturn
inwards. Kepler's order (cube, tetrahedron, dodecahedron, icosahedron, octahedron) is the best
possible: it ties with the three orders got by swapping the twin solids, and the next best scores
2.7 times worse. Still, Earth sits 17% inside the dodecahedron's prediction. The planets keep his
third law instead: a^3/T^2 is 1 to within 0.09%, the residue being each planet's own mass (Jupiter's
0.086%, Saturn's 0.022%).

Starlight. Planck's spectrum peaks at x = 2.8214 by frequency and 4.9651 by wavelength. Its total is
pi^4/15, which gives Stefan and Boltzmann's constant 5.6704e-8 from the exact SI units. The Sun's
luminosity and radius give 5772 K, with its light peaking at 502 nm.

The equation of time. A sundial runs ahead of the clock by up to 16.4 minutes in early November and
behind by 14.2 in mid-February, with smaller swings of +3.7 and -6.5 minutes. It agrees with the clock
four times a year, near 15 April, 13 June, 1 September and 25 December. This comes from the orbit's
eccentricity and the axis's tilt alone.

## Joins to earlier stops

- Stop 28: the collinear Lagrange points (found again to 2e-16), the mass ratio of Earth and Moon.
- Stop 1: the five solids' inner and outer spheres.
- Stop 23 holds Mercury's perihelion and the bending of light; they are not repeated.
- Stop 29's facets of a solid.

## Not predicted, read from the data

- Newton's method needed 4, 4, 5, 7, 8 steps for e = 0.1, 0.3, 0.6, 0.9, 0.99 from Danby's start.
- The worst of the 120 Kepler orders (octahedron, icosahedron, cube, tetrahedron, dodecahedron from the
  outside) scores 1.77, 25 times the best.
- Roche lobes: Eggleton's fit is low by 0.65% and 0.27% for q = 0.1 and 0.3, high by 0.25%, 0.50%,
  0.37% for q = 1, 3, 10.
- Hill's next term: the remainders over r_H^3 run -0.062, -0.088, -0.100, -0.106 for mu = 1e-3 to 1e-6,
  towards -1/9.
- The second extremes of the equation of time are +3.68 minutes (day 133) and -6.51 (day 206).

## Limits

1. Kapteyn's bound was checked only where q^n is representable (see slip b).
2. The singular branch was followed from pi/2 down to 0.05 only; other branches were not searched.
3. Polytropes without rotation or composition; Chandrasekhar's mass without corrections.
4. Roche lobes for point masses in circular orbits; five mass ratios.
5. Kepler's comparison uses one modern set of mean distances (J2000); Wikipedia's Saturn (9.5826 AU),
   another average, would change the numbers by about 0.5%, not the order.
6. The equation of time for one idealised year (see slip c).
7. Not found in a source (rows 824, 826, 828, 831, 835, 837, 844): Kapteyn's bound, the singularity at
   pi/2, Horedt's n = 3 and 4 values, the polytrope energy, Hill's second term, the optimality of
   Kepler's order, the second extremes. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop39.build   # about 30 seconds; needs the data of stops 1, 28 and a tool of stop 29
    uv run python -m atlas.stop39.judge
