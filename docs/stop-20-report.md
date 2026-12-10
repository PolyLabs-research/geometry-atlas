# Stop 20 report: global analysis, analysis on manifolds

2026-12-10. Predictions: docs/stop-20-predictions.md (commit efba213, before any code).
Verdicts: data/globalanalysis/judge.json. Sources: docs/sources.md rows 330 to 358.

## Result

7 of 7 held.

| | Prediction | Result |
|---|---|---|
| G1 | Harmonic chains = Betti numbers on 60 complexes of stop 12; heat traces add up to the Euler characteristic | held (60) |
| G2 | Vertex-graph spectra of 22 regular polytopes; the 600-cell's and its 42 quotients' from stop 13's character table; six smallest multiplicities = the smooth ones | held (22 + 42) |
| G3 | Spectrum of the smooth Laplace operator on the 42 quotients of the 3-sphere, three ways; 23 first eigenvalues; 23 different spectra; heat trace; Weyl's law | held (42) |
| G4 | (a) Vertices of 99 simple shapes by descending edges = stop 5's h-vector; (b) 24 geodesics on spheres have (n - 1) floor(L/pi) negative directions | held (99 + 24) |
| G5 | Lefschetz numbers of 49,846 symmetries of 24 polytopes, three ways; counts against stops 3 and 12 | held (24) |
| G6 | 17 singular functions x 20 perturbations: complex critical points = nodes of the diagram; signed count of the real ones | held (17) |
| G7 | Angle defects of 16 shapes and their duals | held (16) |

One wording slip of mine, which changed nothing: G3 (b) spoke of "the 12 classes acting on one side"; 22
classes do (12 and the mirror images of 10 of them). The relation holds for all 22 (imprecision 13).

What each check is worth. G3 (c) was the most open: 23 pairs of numbers worked out by hand from invariants
of small degree. G2 (b) and (c) and G3 (d) join three earlier stops through one formula and could have
failed on any of 42 manifolds. G6 (b) was 17 hand-derived indices. G4 (a) compares coordinates with face
counts for 99 shapes; G4 (b) is a finite-difference count that had to come out as a whole number each
time. G1, G5 and G7 are theorems: what they test is the atlas's own complexes, symmetry groups and face
counts, a second way. G7 is the weakest.

Before the build (after the predictions were committed) a self-test of the tools showed: one geodesic
(2-sphere, length 0.3 pi, no negative direction); x^2 + y^3 with one perturbation (2 critical points); the
cube's and icosahedron's defects and their 9 and 15 mirrors; counts of polynomials for the trivial group.
The first build stopped at the Lefschetz step on a coding error of mine (a negative power of -1); the
steps before it gave the same numbers on the rerun. A rounding in the construction of the duals, which
made one unpredicted column unreliable, was corrected before this report.

## What was built (data/globalanalysis/)

- hodge (60 complexes, 27,516 cells).
- graph_spectra (23 regular polytopes), quotient_graph_spectra (42).
- space_form_spectra (42), space_form_multiplicities (5,082 rows: class, k, multiplicity for k up to 120).
- morse_polytopes (99), geodesics (24).
- lefschetz (117 rows), lefschetz_summary (24).
- morsifications (17), critical_points (1,820, of which 414 real).
- angle_defects (16).

## The pieces, in plain terms

Harmonic chains. On a manifold cut into cells, a Laplace operator acts on the chains of each dimension.
The chains it sends to zero are counted by the Betti numbers: (1, 0, 0, 1) for all 42 three-manifolds of
stop 12, (1, 6, 1) for the surface of genus 3, (1, 0, 0, 2, 0, 0, 1) for the product of two 3-spheres.
Finite homology groups such as Z2 + Z10 leave no trace. The alternating sum of the traces of
exp(-t Laplace) is the Euler characteristic for every t (to 1e-12): the smallest case of the heat-equation
route to index theorems.

Spectra of graphs. The 600-cell's 120 vertices are a group, and its 12 neighbours of the identity a
conjugacy class. So its nine eigenvalues can be read off stop 13's character table: 12 (1 - chi/chi(1))
with multiplicity chi(1)^2, that is 1, 4, 9, 16, 25, 36, 9, 16, 4. The same table gives the spectrum of each
of the 42 quotient graphs.

The sound of 42 manifolds. On the 3-sphere the eigenvalue k(k + 2) comes with (k + 1)^2 functions; on a
quotient only the functions unchanged by the group remain. Their number was computed three ways. The first
note above silence: 3 on the sphere, 8 on projective space and on every lens space, 24 for the quaternion
and binary dihedral spaces, 48 for the binary tetrahedral, 168 (13 functions) for Poincare's sphere. Two
of the 42 sound alike exactly when they are mirror images: 23 kinds, 23 spectra (Ikeda's theorem). At very
short times the heat trace gives the order of the group to 11 digits; counting eigenvalues up to k = 1,000
gives it to 0.15%.

Discrete against smooth. For every one of the 42, the six lowest eigenvalues of the quotient graph have
the multiplicities of the six lowest of the smooth manifold.

Morse theory. Tilt a simple polytope so that no edge is level. The number of vertices with j edges going
down is the j-th entry of stop 5's h-vector, whatever the tilt: 99 shapes, up to 4,320 vertices in 6
dimensions (1, 120, 951, 2176, 951, 120, 1). On a space of paths the same idea counts geodesics: between two
points of the n-sphere the geodesic of length L has (n - 1) floor(L / pi) directions in which it can be
shortened, one batch of n - 1 for each time it passes the antipode.

Fixed points. For a symmetry of a sphere, the faces it maps to themselves, counted with signs, give
1 + det or 1 - det, which is the Euler characteristic of what it fixes. Of the 600-cell's 14,400 symmetries,
7,200 give 0 and 7,200 give 2; the 6,061 without a fixed point are all rotations, the number stop 12
started its census from. A mirror-reversing symmetry of the 3-sphere always has a fixed point.

Singular points. Nudge a function with a singular point and the point splits into ordinary critical
points: as many as the diagram has nodes (stop 18's numbers, by a different computation), all
non-degenerate. Of these some are real; counted as +1 for a maximum or minimum and -1 for a saddle they
always add up to the same number: 1 or 0 for the A series, 0 or -1 for D and E, -2 for x^2 y - y^3.

Angle defects. At each vertex of the 16 shapes the angles fall short of a full turn by 4 pi / vertices;
on the duals the shortfalls differ from vertex to vertex and add up to 4 pi.

## Joins to earlier stops

- Stop 1: coordinates of 23 regular polytopes, 99 simple shapes and the 16 three-dimensional shapes;
  group orders; face counts.
- Stop 3: the number of symmetries with a fixed space of each dimension, for 19 groups.
- Stop 5: h-vectors of 99 shapes. Stop 7: the difference set behind the 7-point torus.
- Stops 10 and 12: the 60 complexes, the census of 42 classes and 23 kinds, the 6,061 free rotations.
- Stop 13: the character table of the group of 120 and the Molien series of 12 groups.
- Stop 18: the Milnor numbers of 16 simple singularities.

## Not predicted, read from the data

- The Laplace operator on the 600 cells of the 600-cell has the spectrum of the vertex graph of the
  120-cell (27 different eigenvalues): the two are dual. The 120-cell's six lowest eigenvalues also have
  multiplicities 1, 4, 9, 16, 25, 36.
- Poincare's sphere has eigenvalues only for k = 12, 20, 24, 30, 32, 36, 40, 42, ..., each with k + 1
  functions until k = 60, where there are 122.
- At a longer time (t = 0.05) the heat trace no longer gives the order alone: the ratio runs from 1.0000
  (sphere, projective space, quaternion space) to 3.20 (binary tetrahedral x Z5). What is heard there is
  the shortest closed geodesic.
- Weyl's ratio is 1.0015 when the group contains the antipodal map and 1.0000 when its order is odd.
- The 600-cell's symmetries by what they fix: nothing 6,061; two points 7,140; a circle 1,138; a 2-sphere
  60 (the mirrors); everything 1. For the icosahedron on the 2-sphere: 45 fix nothing, and all 45 reverse
  orientation.
- Real critical points seen over the 20 perturbations: 0 or 2 (A even, E6), always 1 (A odd), 0 or 4 (D4,
  D6, D8, E8), 1 or 3 (D5, D7, E7), always 2 for x^2 y - y^3. The last is Thom's elliptic umbilic and
  x^2 y + y^3 his hyperbolic one; his seven catastrophes are A2 to A5, the two forms of D4, and D5.

## Limits

1. Finite complexes stand in for smooth forms (Hodge's theorem in Eckmann's form). The smooth Laplace
   operator appears only on round spheres and their quotients, where polynomials give the spectrum; no
   equation is solved numerically on a general manifold.
2. Functions only: no spectra on forms, no eta invariants or torsion.
3. Index theory in its smallest cases (Euler characteristic, Lefschetz numbers). No Dirac or signature
   operator.
4. Morse theory for height functions on polytopes and for geodesics on round spheres, with paths of 60
   segments standing in for the infinite-dimensional space of paths.
5. Five large groups were sampled (5,000 symmetries each), not listed in full.
6. The join to stop 3's sphere harmonics that I had announced was not possible: stop 3's table leaves out
   the 3-sphere (the rotation algebra of 4-space is not simple). The join went to stop 13.
7. Double precision; an eigenvalue below 1e-8 counts as zero (the smallest positive one is 0.146).

## Reproduce

    uv run python -m atlas.stop20.build   # under two minutes; needs the data of stops 1, 3, 5, 7, 12, 13, 18
    uv run python -m atlas.stop20.judge
