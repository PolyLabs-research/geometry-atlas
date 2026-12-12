# Stop 39: astronomy and astrophysics. Predictions

Written 2026-12-12 before any stop-39 code existed. Expected numbers: data/expected/stop-39.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 39 had been
computed. Tables read in full and used here: stop 28's lagrange_points, triangular_points,
polygon_equilibria and kepler_orbits; stop 23's solar_system (Mercury's perihelion and the bending of
light are there already and are not repeated); stop 1's five solids.

## What will be built

1. Kepler's equation, by Newton's method and by Bessel's series.
2. Stars as polytropes: the Lane-Emden equation; Chandrasekhar's mass.
3. Roche lobes and Hill's sphere, joined to stop 28's Lagrange points.
4. Kepler's nested solids against the planets; his third law.
5. Black-body light and the Sun's temperature.
6. The equation of time.

## Predictions

- A1. Kepler's equation M = E - e sin E. (a) For e = 0.1, 0.3, 0.6, 0.9, 0.99 and 1,000 values of M,
  Newton's method gives E with |E - e sin E - M| < 1e-14. (b) Bessel's series E = M + sum of
  (2/n) J_n(n e) sin(n M) agrees with it to 1e-10 with 200 terms for e = 0.1, 0.3, 0.6 and with 1,000
  terms for e = 0.9; |J_n(n e)| <= q(e)^n for n = 1 to 1,000 (Kapteyn's bound), with
  q(e) = e exp(sqrt(1 - e^2))/(1 + sqrt(1 - e^2)) = 0.135574, 0.398566, 0.741847, 0.969228 for e = 0.1, 0.3, 0.6, 0.9: below 1 for every
  elliptic orbit, so Bessel's series always converges. (c) The power series of E in e does not: it stops
  at the nearest complex e where 1 - e cos E = 0 and E - e sin E = M. At M = pi/2 that is E = pi/2 + iy with
  y = coth y, y = 1.19967864, e = i/sinh y, |e| = 0.6627434193: Laplace's limit, recalled as 0.6627434193
  (to 1e-9). Found by Newton's method in complex numbers and followed in M from pi/2 down to 0.05, the
  nearest such e on this branch is nearest at M = pi/2.
- A2. The Lane-Emden equation theta'' + (2/xi) theta' + theta^n = 0, theta(0) = 1, theta'(0) = 0.
  (a) First zero xi_1 and omega = -xi_1^2 theta'(xi_1): n = 0: 2.44949, 4.89898; n = 1: 3.14159, 3.14159; n = 1.5: 3.65375, 2.71406; n = 2: 4.35287, 2.41105; n = 3: 6.89685, 2.01824; n = 4: 14.97155, 1.79723
  (n = 0 and 1 exact; the others recalled; to 1e-5). (b) Central over mean density xi_1^3/(3 omega):
  1.0000 (n = 0), 3.2899 (n = 1), 5.9907 (n = 1.5), 11.4025 (n = 2), 54.1824 (n = 3), 622.4083 (n = 4) (to 1e-4 relative). (c) n = 5 has no zero and
  -xi^2 theta' tends to sqrt 3: within 1e-5 of it at xi = 1000; and theta = (1 + xi^2/3)^(-1/2) (to 1e-9).
  (d) The gravitational energy of the polytope, computed as -integral of G m(r) dm/r, is
  -(3/(5 - n)) G M^2/R for n = 0, 1, 1.5, 3 (to 1e-6 relative). (e) For n = 3 with the pressure of fully
  relativistic electrons (two nucleons per electron), the mass is omega_3 sqrt(3 pi)/2 (hbar c/G)^(3/2)/(2 m_u)^2
  = 1.4563 solar masses (CODATA 2018 constants; to 1e-4 relative): Chandrasekhar's mass.
- A3. Two masses in circular orbit, separation 1, mass ratio q = m2/m1. (a) For stop 28's mass ratio
  (m2/(m1 + m2) = 0.012150585), the point between them where the forces in the turning frame balance is
  stop 28's L1, x = 0.8369151288 (to 1e-9). (b) The volume of the region round each body bounded by the
  equipotential through L1 (Roche's lobe), as the radius of a sphere of the same volume, agrees with
  Eggleton's formula 0.49 q^(2/3)/(0.6 q^(2/3) + ln(1 + q^(1/3))) to 1% (recalled): 0.20677, 0.28103, 0.37892, 0.47607, 0.57817
  for q = 0.1, 0.3, 1, 3, 10. (c) For m2/(m1 + m2) = 1e-3, 1e-4, 1e-5, 1e-6 the distances of L1 and L2 from
  the small body are r_H (1 - r_H/3) and r_H (1 + r_H/3) to within r_H^3, r_H = (mu/3)^(1/3) (Hill).
- A4. (a) Inradius over circumradius from stop 1's coordinates: tetrahedron 1/3, cube and octahedron
  1/sqrt 3 = 0.577350, dodecahedron and icosahedron 0.794654 (to 1e-12). (b) With the planets'
  mean distances (AU; recalled) Mercury 0.38709927, Venus 0.72333566, Earth 1.00000261, Mars 1.52371034,
  Jupiter 5.20288700, Saturn 9.53667594, the ratios of neighbours are 0.54557 (Saturn/Jupiter), 0.29286 (Jupiter/Mars), 0.65629 (Mars/Earth), 0.72333 (Earth/Venus), 0.53516 (Venus/Mercury).
  Kepler placed cube, tetrahedron, dodecahedron, icosahedron, octahedron between them from the outside
  in. Of the 120 orders, measured by the sum of squared logarithms of planet ratio over solid ratio, his
  and the three got by swapping cube with octahedron or dodecahedron with icosahedron are the best four,
  tied (score 0.071161; the fifth 0.189223), because the tetrahedron must take the smallest ratio and the
  two pairs of equal solids must take the two smallest and the two largest of the rest. His worst
  misfit is Earth in Mars, -17.4%. (c) With the sidereal periods (years; recalled) 0.2408467,
  0.61519726, 1.0000174, 1.8808476, 11.862615, 29.447498, a^3/T^2 is 1 within 0.2% for all six.
- A5. (a) The integral of x^3/(e^x - 1) is pi^4/15 = 6.493939402 (to 1e-10); x^3/(e^x - 1) is largest at
  x = 2.821439372 and x^5/(e^x - 1) at x = 4.965114231 (recalled; to 1e-8). With the exact SI constants Wien's
  constant hc/(x k) is 2.8977720e-03 m K and Stefan and Boltzmann's 2 pi^5 k^4/(15 h^3 c^2) = 5.670374e-08 W m^-2 K^-4.
  (b) The Sun (L = 3.828e26 W, R = 6.957e8 m, recalled) has effective temperature 5772.0 K (to 0.5 K) and its
  light in wavelength peaks at 502.0 nm.
- A6. The equation of time (apparent less mean solar time) for an orbit of eccentricity 0.0167086, axial
  tilt 23.4393 degrees and perihelion at longitude 282.9373 degrees, the year counted from 1 January
  with perihelion on day 2.5: its largest value is +16.4 minutes near day 306, its smallest -14.2 near day
  41, with a second maximum +3.7 near day 133 and a second minimum -6.4 near day 206; it is zero four
  times, near days 104, 163, 243, 358 (all recalled; to 0.3 minutes and 3 days).

## Borrowed theorems

Kepler; Bessel; Laplace's limit; Lane and Emden; Chandrasekhar; Roche, Eggleton, Hill; Kepler's
Mysterium Cosmographicum; Planck, Wien, Stefan and Boltzmann; the equation of time.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
