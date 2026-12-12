# Stop 47: classical thermodynamics, heat transfer. Predictions

Written 2026-12-12 before any stop-47 code existed. Expected numbers: data/expected/stop-47.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 47 had been
computed. Tables read in full and used here: stop 34's solid_surfaces (first notes and the gap to the next:
at least 2.45 times, the octahedron's), stop 1's corners of the five solids, stop 25's faces of a solid.

## What will be built

1. Heat engines: Carnot, Otto, Diesel by integrating along their paths; random cycles in the T-S plane.
2. Heat spreading over the surfaces of the five solids, in time.
3. The Stefan problem: a melting front.
4. Radiation between the faces of the cube and the tetrahedron (view factors).
5. Van der Waals's gas: the critical point and Maxwell's equal areas.

## Predictions

- H1. An ideal gas with gamma = 1.4 (pV = T, c_v = 5/2), each cycle integrated numerically along its strokes
  (work = integral of p dV, heat taken in = integral of the positive part of c_v dT + p dV): Carnot between
  temperatures 1 and 0.3 has efficiency 0.700000; Otto with compression ratio 8, 1 - 8^(-0.4) = 0.564725;
  Diesel with compression 18 and cut-off 2, 1 - (1/gamma) 18^(-0.4) (2^1.4 - 1)/(2 - 1) = 0.631578 (all to 1e-8). Of
  10,000 random closed polygons in the temperature-entropy plane between temperatures 0.3 and 1 (work = their
  area, heat in = integral of T dS where S increases), none is more efficient than Carnot's 0.7, and the
  rectangle reaches it (to 1e-12).
- H2. Heat on the surface of each solid (edge 1, insulated, linear finite elements on stop 34's covering of the
  surface by triangles (squares and pentagons fanned from their centres), each triangle cut into 16 x 16 (stop 34's
  middle mesh), Crank-Nicolson in time with step 0.005/l), all heat starting at one corner: the spread about the mean falls between t = 6/l and 10/l at
  the rate l, the first non-zero note of the same mesh (to 1e-4 relative), and within 1% of stop 34's
  extrapolated note: 13.1595 (tetrahedron), 7.1554 (octahedron), 4.1661 (cube), 2.8993 (icosahedron), 1.2170 (dodecahedron). The window: in
  stop 34 the first note is threefold and the next one is at least 2.45 times it (octahedron), so from t = 6/l the
  next notes' share of the slope is below about exp(-2 x 1.45 x 6) = 3e-8 of their starting weight; the time step
  adds (l dt)^2/12 = 2e-6 to the rate.
- H3. A solid at its melting temperature 0 heated to 1 at x = 0 (Stefan number 1, diffusivity 1): the front is
  at 2 lambda sqrt t with lambda exp(lambda^2) erf(lambda) = 1/sqrt pi, lambda = 0.620063 (Neumann); an enthalpy
  method on a grid of step 0.002 puts the front within 1% of 2 lambda sqrt t = 1.240125 sqrt t at t = 0.25, 0.5, 1.
- H4. Fraction of the radiation leaving one face that reaches another (view factor), by tracing a million rays per
  face (cosine-weighted) and, for parallel squares, by Hottel's formula: opposite faces of a cube 0.199825
  (Hottel; recalled), adjacent faces (1 - that)/4 = 0.200044; each face of the regular tetrahedron sends 1/3 to each
  of the others (symmetry), all within 4 standard errors.
- H5. Van der Waals, reduced: p = 8T/(3V - 1) - 3/V^2. (a) The critical point (p, V, T) = (1, 1, 1) is where
  dp/dV = d^2p/dV^2 = 0 (to 1e-10), and p_c V_c/(R T_c) = 3/8 in the original units (to 1e-10, for any a and b). (b) At T = 0.9, Maxwell's
  equal areas give the saturation pressure 0.647 (recalled; to 1e-3).

## Borrowed theorems

Carnot, Clausius; Otto and Diesel cycles; Fourier; the heat kernel and the spectrum (stop 34); Stefan and
Neumann; Lambert's cosine law, Hottel's formula for parallel rectangles, summation of view factors; van der Waals and Maxwell.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
