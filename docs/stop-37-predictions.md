# Stop 37: fluid mechanics. Predictions

Written 2026-12-12 before any stop-37 code existed. Expected numbers: data/expected/stop-37.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 37 had been
computed. Tables read in full earlier and used here: stop 34's regular_polygons (torsion P, largest u,
lowest note, for edge 1), stop 25's polygon_capacity (capacity for circumradius 1), stop 1's coordinates.

Fluids in and round the atlas's shapes: slow flow through pipes whose section is a regular polygon,
ideal flow round a moving polygon, vortices on a sphere at the corners of the solids; and four classical
results: waves on water, the boundary layer, the vortex street.

## What will be built

1. Steady and starting flow in pipes of polygonal section.
2. The added mass of a polygon moving through ideal fluid.
3. Point vortices on a sphere at the solids' corners.
4. Water waves: dispersion, Kelvin's wake, ripples.
5. Boundary layers: Blasius, the stagnation point, separation.
6. Karman's vortex street.

## Predictions

- Q1. Flow along a pipe driven by a pressure gradient G, viscosity mu: the speed w solves
  -Laplacian w = G/mu in the section with w = 0 on the wall, so w is half of stop 34's torsion function
  (in units G/mu = 1) and the flow rate is P/4. (a) Friction factor times Reynolds number (Fanning's, on
  the hydraulic diameter D = 4A/L): D^2 A/(2Q) = 40/3 for the triangle, 2/P = 14.22708 for the square,
  15.05 for the hexagon (recalled; to 0.01), rising with the number of sides (13.3333, 14.2271, 14.7374, 15.0546, 15.2654, 15.4127, 15.5197, 15.5998, 15.6615, 15.7099 from
  stop 34's P for n = 3 to 12) and below the round pipe's 16. (b) Largest speed over mean speed: 20/9 for
  the triangle, 2.09626 for the square, falling with n and above the round pipe's 2. The triangle's two
  values are met to 1e-5 of their size. (c) Starting from
  rest, the flow reaches its steady state at a rate set by stop 34's lowest note: computed afresh by
  finite elements in time (n = 3, 4, 6, kinematic viscosity 1), the gap to the steady flow rate shrinks
  between t = 6/lambda_1 and 10/lambda_1 by the factor exp(-4) to within 1e-3 of the rate lambda_1.
- Q2. A regular polygon moving through ideal fluid at rest carries with it an added mass, the same in
  every direction (n >= 3), equal to the displaced mass times 2 pi c^2/A - 1, c being stop 25's capacity:
  1.5811, 1.1884, 1.0878, 1.0486, 1.0298, 1.0197, 1.0137, 1.0099, 1.0074, 1.0057 for n = 3 to 12, falling to the circle's 1 (the square's is given in books as
  1.188, recalled). A boundary-element solution of the flow round the polygon gives the same for n = 3,
  4, 6, 12 within 0.5%, and the same in two directions at right angles within 1e-6.
- Q3. Equal point vortices on the unit sphere at the corners of a solid (each moves with the velocity
  the others induce, dx_i/dt = (1/4 pi) sum over j of x_j cross x_i/(1 - x_i.x_j)): (a) every solid's
  corners stand still (speeds below 1e-12). (b) The motion of small displacements has only purely
  imaginary or zero rates for the tetrahedron, octahedron and icosahedron, and a rate with positive real
  part above 0.01 for the cube and the dodecahedron (Kurakin; recalled). (c) Followed in time from a
  displacement of size 1e-6, the octahedron's vortices stay within 1e-4 of their corners to t = 100, and
  the cube's leave theirs by more than 0.1.
- Q4. Water. (a) Waves of wavenumber k on depth h: omega^2 = g k tanh(kh); the group speed over the
  phase speed is 1/2 in deep water and 0.775721 at kh = 1 (by numerical derivative, to 1e-6). (b) Behind a ship
  at speed U each wave it makes satisfies (phase speed) = U cos(angle), and its energy travels at the
  group speed; the widest angle the energy reaches from the track is Kelvin's arcsin(1/3) = 19.4712
  degrees in deep water (to 1e-4), within 0.2 degrees of that for U = 0.5 sqrt(gh), and arcsin(sqrt(gh)/U) =
  41.8103 and 30 degrees for U = 1.5 and 2 sqrt(gh) (to 0.01). (c) With surface tension 0.0728 N/m the
  slowest ripple on deep water travels at (4 g sigma/rho)^(1/4) = 0.23119 m/s and is 1.7116 cm long
  (by numerical minimisation, to 1e-5 of their size).
- Q5. Boundary layers, by shooting. (a) Blasius, f''' + f f''/2 = 0, f(0) = f'(0) = 0, f' -> 1:
  f''(0) = 0.332057; displacement thickness 1.72079; momentum thickness 0.664115 = 2 f''(0); f' = 0.99 at
  4.910 (all recalled; to 1e-5, the last to 1e-3). (b) In the family f''' + f f'' + b (1 - f'^2) = 0 the
  stagnation point b = 1 has f''(0) = 1.232588, and the wall shear f''(0) vanishes (separation) at
  b = -0.198838 (recalled; to 1e-5).
- Q6. Two rows of point vortices, strengths +1 and -1, spacing a along each row, the rows h apart and
  shifted by a/2. (a) The street moves along itself at speed tanh(pi h/a)/(2a), every vortex alike (to
  1e-12). (b) Of all its small disturbances with wavelengths 8a/m (8 vortices of each row in a period),
  the fastest-growing rate is above 0.01/a^2 for h/a = 0.2, 0.25, 0.3, 0.35 and below 1e-6/a^2 at Karman's
  h/a = arcsinh(1)/pi = 0.280550.

## Borrowed theorems

Poiseuille and Boussinesq on pipes; the added mass of a cylinder and its outer conformal radius (Polya
and Szego); Bogomolov and Kurakin on vortices on a sphere; Airy, Stokes, Kelvin, Havelock on water
waves; Prandtl, Blasius, Hiemenz, Falkner and Skan, Hartree on boundary layers; Karman and Lamb on the
vortex street.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
