# Stop 48 report: mechanics of deformable solids

2026-12-12. Predictions: docs/stop-48-predictions.md (commit 7c0342e, before any code). Amendment 1:
docs/stop-48-amendment-1.md (commit d2cbce0, after the first judge, before the amended comparison).
Verdicts: data/elasticity/judge.json. Sources: docs/sources.md rows 962 to 989.

## Result

6 of 7 held, counting the amendment. E6 FAILED and is kept: the hoop stress at the edge of the hole, read by a
quadratic through the three innermost cells of the sector touching the x axis, came out -1.0137 where -1 +- 0.01
was predicted (the 90-degree value, 2.9966, held). The innermost cell of each sector touching a symmetry axis
carries a local mesh error at the corner where hole and axis meet (-0.0092 against about -0.0034 in the cells
around it), and the quadratic magnifies it. Amendment 1 (E6b) read the same solution from the displacements on
the hole (hoop stress = hoop strain there, since the radial stress is 0): 3.0011 and -1.0086, held, the second
with 0.0014 to spare. Two further slips, recorded as imprecision 38: I wrote that the finite rim moves the answer
about 0.1%, but the exact solution of the same ring moves it 0.19% at 90 degrees and 0.44% at 0; and my proposal
for this stop named stop 6's elliptic integrals, which stop 6 does not have (stop 31's mean was used instead).

| | Prediction | Result |
|---|---|---|
| E1 | Rigidity of frames on stop 1's edges: 16 solids, 14 simplicial shapes (Whiteley, Kalai), 41 simple shapes | held (71) |
| E2 | Spring networks: swelling mode of 39 regular shapes, simplex and cube spectra | held (53) |
| E3 | Spring lattices on stop 7's lattices: isotropic exactly for A2, D4, E6, E7, E8; cubic constants | held (16) |
| E4 | Euler's buckling loads by beam elements | held (6) |
| E5 | Euler's elastica: loads and chords against Legendre's integrals; ends touching; stop 31's mean | held (8) |
| E6 | Kirsch's hole: hoop stress 3 and -1 at the hole, from the innermost cells | FAILED (2) |
| E6b | Amendment 1: the same, from the displacements on the hole | held (2) |

What each check is worth. E1 is a sharp test of the theorems: 71 rigidity matrices, each rank unambiguous (every
kept singular value at least 0.14 of the largest, every dropped one below 5e-16), every edge count equal to stop
1's f1. E2 (a) found the swelling mode in all 39 shapes to a residual of 3e-15, and (b), (c) are exact spectra with
their multiplicities. E3 checks each shell's size against stop 7's kissing number and isotropy against stop 43's
design strengths (the 24-cell's 5 gives isotropy; the cube and cross-polytopes' 3 do not). E4 met 1e-6 with room
(worst 4e-8). E5's shooting agrees with Legendre's integrals to 9e-15, so it is a check of my formulas more than
of the solver. E6b's margin is thin, and half of its departure from -1 is the finite rim, which I underestimated.

Self-tests before the build: the buckling and elastica tools were each run once on the pinned case and the
90-degree elastica to see they worked.

## What was built (data/elasticity/)

- frames (170 shapes of stop 1 in dimensions 2 to 8 with d V <= 2400), breathing (39), spring_spectra (by
  eigenvalue), lattice_elasticity (16), buckling (18: 6 cases at 50, 100, 200 elements), elastica (6),
  kirsch_hole (120 sectors), kirsch_hole_nodes (121 nodes on the hole, with the exact ring); build_log.json.

## The pieces, in plain terms

- Frames. Build a polytope's edges from stiff bars joined at free hinges. Is it rigid? Maxwell's count (bars
  against the freedoms of the corners) is only a first guess; the true answer is the rank of a matrix. Triangle-
  faced solids are rigid; a cube frame folds 6 independent ways, a dodecahedron 24, the truncated
  icosidodecahedron 174 (one per diagonal its faces would need). In 4 dimensions and up, frames whose facets are
  all simplices are rigid with spare bars: the 600-cell has 250 independent ways to pre-stress its bars.
- Springs. Replace bars by springs and hang a unit mass at each corner. The whole shape swelling evenly is
  always a way to vibrate, at a rate set by the corner's number of edges and the shape's roundness. A simplex's
  sounds are just three numbers (d+1, (d+1)/2, 1); a hypercube's are all the same (2).
- Spring lattices. Put springs between nearest neighbours of a lattice. Most such crystals are stiffer in some
  directions than others; those whose neighbours are spread evenly enough (a 4-design: A2, D4, E6, E7, E8) respond
  the same in every direction. The face-centred cube's spring crystal has the classical 2:1:1 constants; the
  body-centred one has no resistance to one kind of shear.
- Buckling. A column pushed along its length bows out at Euler's load: pi^2 when both ends are pinned, four
  times that when both are clamped, a quarter when one end is free, 20.19 when one is clamped and one pinned.
- The elastica. Push past Euler's load and a pinned strut bends far; its shape and load come from elliptic
  integrals. At 90 degrees of end turn the load is 1.3932 times Euler's, which is 2 divided by the square of
  Gauss's mean of 1 and sqrt 2 (stop 31). At 130.71 degrees the ends meet, at 2.1834 times Euler's load.
- Kirsch's hole. Pull a plate with a round hole: the edge of the hole beside the pull carries three times the
  stress, and the edge in line with it is squeezed by the same stress the plate is pulled with.

## Joins to earlier stops

- Stop 1: every frame, every spring network, and the lattices' neighbour shells (hexagon, square, cuboctahedron,
  cube, cross-polytopes, 24-cell and the 20-, 40-, 72-, 126- and 240-corner shapes) are its shapes, with its
  f-vectors and circumradii. Stop 7: the lattices' determinants and kissing numbers. Stop 43: design strengths.
  Stop 31: the arithmetic-geometric mean in the elastica.

## Not predicted, read from the data

- Of the 91 other frames in dimensions 4 to 8 (neither simple nor regular simplicial), 30 are infinitesimally
  rigid, among them the 24-cell (10 stresses) and the root polytopes of E6, E7, E8 (309, 1,162 and 4,836 stresses).
  The rectified simplices of dimensions 4 to 8 (10, 15, 21, 28, 36 corners) are isostatic: rigid with no
  spare bar. Some frames have both mechanisms and stresses (4d-0010: 24 and 2, where Maxwell's count says 22).
- Spectra: the octahedron's omega^2 are 1, 2, 3, 4 and the 24-cell's 1, 3, 4 (with 0), all whole numbers. The
  swelling mode is the highest sound for simplices, cross-polytopes, cubes and the 24-cell, but not for the
  icosahedron, dodecahedron, 600-cell or 120-cell (600-cell: 2.29 against a top of 6.55).
- Anisotropy of the cubic lattices Z^d (B_d) is sqrt((d-1)/(d+2)) to the digits shown (0.5 for d = 2 to 0.8367
  for d = 8); A3 gives 0.2, D5 1/7.
- Buckling: with 200 elements the clamped-free load is less accurate (4e-8) than with 50 (1e-9); round-off in
  the stiffness, whose entries grow like the cube of the number of elements.
- Kirsch: away from the axes the cell stresses differ from the exact ring by about 0.005; single triangles by up
  to 0.05 (the cell averages cancel most of it). The displacement reading differs from the exact ring by at most
  0.0045 all round the hole.

## Limits

1. Frames only up to d V = 2400 (170 of stop 1's 1,355 shapes). Rigidity is infinitesimal (first order).
2. Unit springs, unit masses; only nearest neighbours in the lattices; central forces only.
3. Buckling of an ideal straight column; the elastica in the plane, ends allowed to pass through each other.
4. Kirsch on a finite ring (radius 40) with linear triangles; the infinite plate is the limit.
5. Not found in a source (rows 965, 968, 970, 976, 977, 979, 980, 983, 988, 989): my no-stress arguments and the
   swelling formula, the 2:1:1 constants, the isotropic constants, the clamped-pinned load, the beam matrices,
   the 130.7-degree touching, Michell's independence of the constants, Lame's ring. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop48.build   # about 25 seconds; needs the data of stops 1, 7, 31 and 43
    uv run python -m atlas.stop48.judge
