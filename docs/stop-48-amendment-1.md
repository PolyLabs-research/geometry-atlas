# Stop 48, amendment 1 (2026-12-12): Kirsch's hole read from the displacements on the hole

Written after the first judge and before any amended comparison. E6 stays FAILED as committed.

## What was seen

E6 predicted the hoop stress at the hole, by a quadratic through the three innermost cells of a sector,
as 3 +- 0.03 at 90 degrees and -1 +- 0.01 at 0 degrees. The build gave 2.99658 (held) and -1.01368 (failed by
0.0037). Looking at the cells against Kirsch's formula: in every sector away from the axes, the three innermost
cells differ from the formula by nearly the same amount (for example -0.0035, -0.0035, -0.0034 at 9.4 degrees;
the difference runs smoothly from about -0.003 at 0 degrees to +0.005 at 81 degrees). In the two sectors that touch
the axes, the innermost cell alone is off differently: -0.0092 against -0.0034 and -0.0029 at 0.4 degrees, and
+0.0001 against +0.0042 and +0.0052 at 89.6 degrees. The quadratic magnifies that one cell's error, which sits
at the corner where the hole meets a symmetry line. Nothing else was computed.

## E6b (amended measurement, same mesh, same solution)

On the hole r = 1 the radial stress is 0, so in plane stress the hoop stress is E times the hoop strain for any
Poisson ratio: sigma_tt = E (u_r + d u_t / d theta) / r, with E = 1. Read it at the hole's nodes from the nodal
displacements, d u_t / d theta by central differences, and at the two axes with the mirror image (u_t is odd
about both axes). Predicted: 3 +- 0.03 at 90 degrees and -1 +- 0.01 at 0 degrees, the tolerances of E6.

Also reported, not judged: the exact solution of the same ring (radius 1 to 40, the far stress's traction on the
rim; Lame's solution plus Michell's cos 2 theta terms A r^2 + B r^4 + C r^-2 + D, from memory), to separate
what the finite rim does from what the mesh does.
