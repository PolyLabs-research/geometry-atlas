# Stop 32: general topology. Predictions

Written 2026-12-11 before any stop-32 code existed. Expected numbers: data/expected/stop-32.json. From memory
and hand reasoning. Every number below was produced by a script: from a closed formula or a recurrence
where there is one, otherwise typed from memory (marked recalled). Nothing of stop 32 had been computed and
nothing had been downloaded. The earlier tables I join to (stop 1's shapes, stop 10's polytope_surfaces,
stop 12's surfaces) were read in full before writing this.

Spaces with nothing but open sets: all topologies on a few points, closure and complement, the atlas's
polytopes as spaces of finitely many points, Cantor's set as the space that maps onto everything compact,
polygons with their edges glued, the distance between shapes, and a table of the classical examples.

## What will be built

1. Every topology on 1 to 6 points (7 for one search), with its properties.
2. Kuratowski's closure and complement: how many sets one set can give.
3. The boundaries of stop 1's polygons, solids and four regular 4-polytopes as finite spaces.
4. Cantor's set: the 2-adic integers, its square, the interval; Hilbert's curve.
5. All ways of gluing the edges of a polygon in pairs, and what surface results.
6. Hausdorff's distance between the atlas's shapes and the circle or sphere round them.
7. A table of 18 classical spaces against 13 properties, from memory, to be set against the pi-base
   database (topology.pi-base.org), not yet downloaded.

## Predictions

- G1. Topologies on n labelled points, n = 1 to 6. (a) Their number is 1, 4, 29, 355, 6,942, 209,527 (recalled);
  those in which different points have different neighbourhoods (T0): 1, 3, 19, 219, 4,231, 130,023 (recalled);
  connected: 1, 3, 19, 233, 4,851, 158,175 (recalled; the n = 6 value also follows from the others by hand);
  those in which every open set is closed: 1, 2, 5, 15, 52, 203 (the numbers of partitions); those in which
  points are closed: 1 each (the discrete one). Up to relabelling, for n = 1 to 5: 1, 3, 9, 33, 139, and
  1, 2, 5, 16, 63 of them T0 (recalled). (b) On 3 points the numbers of topologies with 2, 3, 4, 5, 6, 8 open
  sets are 1, 6, 9, 6, 6, 1. For n = 2 to 6 exactly 2^n - 2 topologies have 3 open sets (2, 6, 14, 30, 62);
  for n = 3 to 6 exactly 3^n - 3 2^n + 2^(n-1) + 2 have 4 (9, 43, 165, 571); the largest topology that is not
  discrete has 3 2^(n-2) open sets and there are n(n-1) of them (3 and 2; 6 and 6; 12 and 12; 24 and 20; 48 and 30 for n = 2 to 6),
  with none between that and 2^n. (c) Counted a second way, as families of subsets closed under union
  and intersection (all families, n = 1 to 4), the numbers are the same 1, 4, 29, 355.
- G2. Closure and complement. (a) In every topology on 1 to 6 points, starting from any subset, taking
  closures and complements gives at most 14 different sets; and closure of interior of closure of interior
  equals closure of interior, for every subset. (b) The largest number reached is 2 on one point and 4
  on two; it stays below 14 on up to 6 points and reaches 14 on 7 points (recalled). (The number of
  topologies on 7 points is 9,535,241, recalled.) (c) The classical subset of the line,
  A = (0,1) + (1,2) + {3} + the rationals of [4,5], gives exactly 14: its closure is [0,2] + {3} + [4,5],
  its interior (0,1) + (1,2); closure of interior [0,2]; interior of that (0,2); interior of closure
  (0,2) + (4,5); closure of that [0,2] + [4,5]; with A itself these 7 and their 7 complements are all different.
- G3. Polytopes as finite spaces: one point for each face of the boundary, a set of faces being open
  when with each face it holds every face that contains it. For the regular polygons with 3 to 12
  sides, the five solids, the 5-cell, 16-cell, tesseract and 24-cell: (a) the number of points is the
  sum of stop 10's f-vector; the space is T0 and connected and no point can be removed by Stong's rule
  (no point lies under exactly one next-larger face or over exactly one next-smaller); with one more
  point for the whole body the same rule strips the space down to a single point. (b) Open sets: for
  the n-gon the Lucas number L(2n): 18, 47, 123, 322, 843, 2,207, 5,778, 15,127, 39,603, 103,682 for n = 3 to 12; tetrahedron 166
  (Dedekind's 168 less 2); 5-cell 7,579 (7,581 less 2; both recalled); the cube and the octahedron have
  equally many. (c) The chains of faces form a complex whose Betti numbers mod 2 are those of stop
  10's table: 1, 1 for the polygons; 1, 0, 1 for the solids; 1, 0, 0, 1 for the 4-polytopes.
  (d) Smallest spaces with a hole: among T0 topologies on n labelled points none has first Betti number
  above 0 for n <= 3 and exactly 6 have for n = 4 (one shape: two points under two points); none has
  second Betti number above 0 for n <= 5 and exactly 90 have for n = 6 (one shape: three layers of two).
- G4. Cantor's set. (a) Send the whole number with binary digits b0 b1 b2 ... to the point with ternary
  digits 2b0, 2b1, ...: for all pairs x, y of 0 to 1,023 whose difference is divisible by 2^k and not by
  2^(k+1), the images are more than 3^-(k+1) and less than 3^-k apart; and for all triples of 0 to 63
  the two largest of the three 2-adic distances are equal. (b) Splitting the ternary digits of a point
  alternately between two new points sends the 4^k intervals of step 2k one-to-one onto the pairs of
  intervals of step k (k = 1 to 5); and for all pairs of the 1,024 left ends of step 10, the square of
  the distance between the images (the larger of the two coordinate distances) over the distance
  between the points lies between 1/9 and 9. (c) The staircase sends the 2^(n+1) ends of the step-n
  intervals onto the 2^n + 1 fractions k/2^n, each of the 2^n - 1 inner ones being hit exactly twice
  (n = 1 to 12). (d) Hilbert's curve of order k = 1 to 8 visits each of the 4^k cells once and each
  step goes to a cell sharing a side. The limit curve H (from (0,0) to (1,0)) has H(1/2) = H(1/6) =
  H(5/6) = (1/2, 1/2), H(1/3) = (0, 1), H(2/3) = (1, 1), H(1/4) = (0, 1/2), H(3/4) = (1, 1/2),
  H(1/12) = H(11/12) = (1/2, 0), H(5/12) = H(7/12) = (1/2, 1), exactly. For orders 1 to 6, over all
  pairs of cells, squared distance between centres (in cell sides) over the number of steps between
  them is never above 6; its largest value does not fall as k grows and is at least 5 at order 6.
- G5. Gluing the 2n edges of a polygon in pairs. (a) Glued so that the surface has two sides
  ((2n-1)!! ways), the numbers by genus 0, 1, 2, ... are 1; 2, 1; 5, 10; 14, 70, 21; 42, 420, 483; 132, 2,310, 6,468, 1,485 for n = 1 to 6
  (Harer and Zagier; from their recurrence, and as recalled for n = 4, 5, 6). (b) With both directions
  allowed for each pair (2^n (2n-1)!! words, n = 1 to 5): the sphere arises 1, 2, 5, 14, 42 times; for
  the square: sphere 2, torus 1, projective plane 5, Klein bottle 4; and for every word the first
  homology of the glued complex is that of the surface named by its Euler characteristic and
  sidedness (genus g: 2g free generators; k crosscaps: k - 1 free and one of order 2). (c) Gluing
  each side of stop 1's regular 2n-gon to the opposite side by a translation (n = 2 to 12) gives
  genus n/2 rounded down, with the corners falling into 1 class for even n and 2 for odd n, the angles
  round a class adding up to (2n-2) pi for even n and (n-1) pi each for odd n. Gluing opposite sides
  after a half turn gives the projective plane, with n classes of corners.
- G6. Hausdorff's distance, from stop 1's coordinates scaled to circumradius 1. Between the circle and
  the inscribed regular n-gon it is 1 - cos(pi/n): 0.500000, 0.292893, 0.190983, 0.133975, 0.099031, 0.076120, 0.060307, 0.048943, 0.040507, 0.034074 for n = 3 to 12
  (to 1e-9). Between the sphere and the inscribed solid: 0.666667 (tetrahedron), 0.422650 (cube), 0.422650 (octahedron), 0.205346 (dodecahedron), 0.205346 (icosahedron)
  (to 1e-9). For three pairs of polygons (3 and 4, 4 and 5, 5 and 6 sides) the distance found from the
  support functions (largest difference over all directions) equals the one found from the corners
  (largest distance from a corner of one to the other), to 1e-6.
- G7. The table below, written from memory: Y = has the property. Columns, in order: Hausdorff; Tychonoff; normal Hausdorff (T4); compact; Lindelof; separable; first countable; second countable; metrizable; connected; path connected; locally compact (every point has a compact neighbourhood); sequentially compact.

    Y Y Y - Y Y Y Y Y Y Y Y -   real line
    Y Y Y - Y Y Y Y Y - - - -   rationals
    Y Y Y Y Y Y Y Y Y - - Y Y   Cantor set
    Y Y Y - Y Y Y - - - - - -   Sorgenfrey line
    Y Y - - - Y Y - - - - - -   Sorgenfrey plane
    - - - Y Y Y Y Y - Y Y Y Y   Sierpinski space
    - - - Y Y Y Y Y - Y - Y Y   cofinite topology on a countably infinite set
    - - - - Y - - - - Y - - -   cocountable topology on an uncountable set
    Y Y Y - - - Y - - - - Y Y   omega_1 = [0, omega_1) with the order topology
    Y Y Y Y Y - - - - - - Y Y   omega_1 + 1 = [0, omega_1]
    Y Y Y - - - Y - - Y Y Y Y   closed long ray
    Y Y Y Y Y Y Y Y Y Y - Y Y   topologist's sine curve (closed)
    Y Y - - - Y Y - - Y Y - -   Niemytzki (Moore) plane
    Y Y Y Y Y Y - - - - - Y -   Stone-Cech compactification of the integers
    Y Y Y - - - Y - Y - - Y -   uncountable discrete space
    Y Y Y Y Y Y Y Y Y Y Y Y Y   Hilbert cube
    - - - Y Y Y Y Y - Y Y Y Y   indiscrete space on two points
    Y Y Y Y Y - - - - - - Y Y   one-point compactification of an uncountable discrete space

  It breaks none of 19 implications I hold to be theorems (listed in the JSON). Set against pi-base
  (what it states or what follows from its theorems), with each space matched by name: at least 150 of
  the 234 cells are decided there, and at most 2 of the decided cells disagree with mine.

## Borrowed theorems

Alexandrov on finite spaces and preorders; Kuratowski's 14 sets; McCord, Stong on finite spaces and
their cores; the minimal finite models of spheres (Barmak and Minian); Dedekind's numbers; Cantor,
Hausdorff and Alexandrov on images of Cantor's set; Hilbert's curve and its constant 6 (Bauman); the
classification of surfaces; Harer and Zagier; Hausdorff's metric and support functions.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated. If pi-base cannot
be downloaded, G7 is judged on no rows and fails.
