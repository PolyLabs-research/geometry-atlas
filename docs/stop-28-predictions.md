# Stop 28: mechanics of particles and systems. Predictions

Written 2026-12-11 before any stop-28 code existed. Expected numbers: data/expected/stop-28.json. From memory
and hand reasoning. While planning I read, in full, stop 22's radial_levels (33 rows) and the column list
of its so4_shells, and stop 20's graph_spectra (23 polytopes: vertices, edges, traces of the spectra), and
evaluated the closed formulas below to fill the JSON. Nothing else of stop 28 had been computed.

Newton's mechanics on the atlas's shapes: Kepler's problem and its hidden symmetry, rigid bodies made of
the regular solids, frameworks of masses and springs on the regular polytopes, three bodies, and what a
numerical method does to the conserved quantities.

## What will be built

1. Kepler's problem: conserved quantities, the period, time averages, the brackets of the conserved
   vectors, orbits under other power laws (Bertrand).
2. Moments of inertia of stop 1's five solids, full and hollow; Euler's equations for a free body.
3. Masses at the corners and springs along the edges of stop 20's 23 regular polytopes: normal modes.
4. Three bodies: Lagrange's points of the Earth-Moon system, the stability of the triangular points, the
   figure-eight orbit, equal masses on regular polygons.
5. Integrators and slow changes: leapfrog against Runge-Kutta, an adiabatic invariant, Foucault's pendulum.

## Predictions

- M1. Kepler's problem with unit mass and force 1/r^2. (a) For orbits of eccentricity 0, 0.3, 0.6, 0.9 and
  semi-axis 1, integrated over one period: the energy, the angular momentum and the vector
  A = p x L - r/|r| stay fixed (to 1e-9), |A| is the eccentricity, and the orbit closes after 2 pi (to
  1e-8). (b) Poisson brackets at random points of phase space: {L_i, L_j} = e_ijk L_k,
  {L_i, A_j} = e_ijk A_k, {A_i, A_j} = -2 H e_ijk L_k, and L.A = 0, L^2 + A^2/(-2H) = 1/(-2H) (to 1e-10).
  For H = -1/(2 n^2), n = 1 to 5, the last value is n^2, exactly 1 more than stop 22's quantum value
  n^2 - 1. (c) Time averages over a period: of r, 1 + e^2/2; of 1/r, 1; of the potential energy, twice
  the total energy (to 1e-9). Stop 22's 15 hydrogen rows have mean potential = 2 x energy, and its 12
  oscillator rows mean potential = energy/2 (to 1e-9), as for the classical orbits. (d) Under the force
  r^n a nearly round orbit goes from nearest to farthest point through the angle pi/sqrt(3 + n): for
  n = -2, 1, -1, 0, -2.5 (to 1e-4). For n = -2 and n = 1 the angle is still pi and pi/2 on an orbit
  started at 0.7 of the circular speed (to 1e-8); for n = -1 it then differs from pi/sqrt 2 by more
  than 1e-3 (Bertrand).
- M2. (a) The five regular solids of stop 1 with edge 1 and mass 1 have the same moment of inertia about
  every axis through the centre: full, 1/20 (tetrahedron), 1/6 (cube), 1/10 (octahedron),
  (39 phi + 28)/150 = 0.6073555 (dodecahedron), phi^2/10 = 0.2618034 (icosahedron), with phi the golden
  ratio; hollow (the surface alone), 5/3 of those: 1/12, 5/18, 1/6, 1.0122592, 0.4363390 (to 1e-9; the
  dodecahedron's and icosahedron's are recalled).
  (b) A free body with moments 1, 2, 3: spun about the first axis it wobbles with frequency 1/sqrt 3 of
  the spin, about the third with the spin's own frequency (to 1e-5); spun about the middle axis a small
  disturbance grows at the rate 1/sqrt 3 of the spin (to 1e-3); energy and the square of the angular
  momentum are kept (to 1e-10).
- M3. Unit masses at the corners and unit springs along the edges of each of stop 20's 23 regular
  polytopes, moving in the polytope's own space. (a) The sum of the squared frequencies is twice the
  number of edges, the trace of stop 20's spectrum (to 1e-9). (b) The number of motions that cost no
  energy: d(d+1)/2 (the rigid motions only) for the simplices, the cross-polytopes, the icosahedron,
  the 24-cell and the 600-cell; d 2^(d-1) for the d-cube (12, 32, 80, 192, 448, 1024); 30 for the
  dodecahedron; 1200 for the 120-cell. (c) The d-simplex (d = 3 to 8) has squared frequencies d + 1
  (once), (d + 1)/2 (d times) and 1 ((d + 1)(d - 2)/2 times) (to 1e-9).
- M4. (a) The Earth-Moon system (mass ratio 0.012150585, rotating frame, Earth at -ratio): the points of
  rest on the axis are at x = 0.836915, 1.155682, -1.005063 (to 1e-5), with Jacobi constants
  x^2 + y^2 + 2(1 - m)/r1 + 2m/r2 = 3.188341, 3.172160, 3.012147 (to 1e-4; recalled), and
  3 - m + m^2 = 2.987997 at the triangular points. (b) Small motions about a triangular point have
  squared frequencies (1 +- sqrt(1 - 27 m (1 - m)))/2: frequencies 0.95450 and 0.29821 for the Earth-Moon
  system (to 1e-4); all four eigenvalues are purely imaginary for m below (1 - sqrt(23/27))/2 =
  0.0385209 (tested at 0.0384) and not above (tested at 0.0386). (c) Three unit masses started at
  (0.97000436, -0.24308753), minus that, and the origin, with velocities -v/2, -v/2, v,
  v = (-0.93240737, -0.86473146): after the time 6.32591398 all are back (to 1e-5); after a third of it
  each stands where another stood; energy -1.287142 and angular momentum 0 are kept (to 1e-9).
  (d) N unit masses at the corners of the regular N-gon of circumradius 1 (stop 1), N = 3 to 12, turning
  rigidly with squared angular speed (1/4) sum over k = 1 to N - 1 of 1/sin(pi k/N), are in balance:
  the pull on each is that speed squared times its distance from the centre (to 1e-12). For N = 3
  the motion, integrated, returns after one turn (to 1e-8).
- M5. (a) Kepler's orbit of eccentricity 0.6 with 200 steps per period, over 1,000 periods. Leapfrog: the
  energy error in the last 10 periods is no more than 1.5 times that in the first 10, the angular
  momentum is kept to 1e-10, and halving the step divides the energy error by 4 (to 0.3). Runge-Kutta
  of order 4: the energy error after 1,000 periods is more than 50 times that after 10.
  (b) An oscillator whose frequency goes from 1 to 2 as 1.5 + 0.5 tanh(t/T): for T = 20 the energy
  doubles (to 1e-5) and energy/frequency changes by less than 1e-6; for T = 0.01 energy/frequency
  changes by more than 20%. (c) Foucault's pendulum (40 swings a day, in the frame of the turning
  Earth): in one day its plane turns by -2 pi sin(latitude): -3.1415927, -4.7313631, -6.2831853 at
  latitudes 30, 48.85 and 90 degrees (to 1e-3).

## Borrowed theorems

Kepler's laws; the Laplace-Runge-Lenz vector and its so(4); the virial theorem; Bertrand's theorem;
Euler's equations and the instability of the middle axis; Maxwell's count, Dehn's and Whiteley's
rigidity theorems; Lagrange's and Euler's points, Routh's criterion; Chenciner and Montgomery's
figure-eight (Simo's numbers); Lagrange's relative equilibria; symplectic integration; adiabatic
invariants; Foucault.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.

## Amendment 1 (2026-12-11, before any stop-28 code)

An arithmetic slip in M5 (c) as committed: -2 pi sin(48.85 degrees) is -4.7311722, not -4.7313631. The
formula and the value in the JSON are right; the difference (1.9e-4) is inside the stated tolerance. Found
on re-reading, before any code. Recorded as an imprecision.
