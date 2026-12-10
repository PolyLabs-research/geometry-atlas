# Stop 5: combinatorics. Predictions

Written 2026-12-10 before any stop-5 code existed. Expected numbers: data/expected/stop-05.json.
From memory. After the build each item gets a row in docs/sources.md.

Route note. Michael wrote "Go on 4" after stop 4 was finished; I read it as go on the next stop.
With the start block 51 + 52 + 53, combinatorics (05) ties three ways at link 9 (to 51, to 52, to 11).
I enter it from the geometry block, through 51 (finite geometries, designs, matroids) and 52 (face
counts of polytopes), as in docs/route.md.

## What will be built

1. Finite geometries and designs. The fields with 2, 3, 4, 5, 7, 8, 9 elements, built from scratch; the
   projective and affine planes over them and the projective 3-spaces over 2 and 3 elements, as lists of
   points and lines; each checked to be a block design; the size of each one's symmetry group, by
   orbit-stabiliser search; all Steiner triple systems on 7 and 9 labelled points; and a table of the
   orders 2 to 30 for which a projective plane can or cannot exist.
2. Matroids of mirrors. For each stop-1 group whose mirrors meet in at most 30,000 different subspaces:
   every such subspace (flat), the Moebius numbers, the characteristic polynomial, and the number of
   bases where that is at most 3 million subsets to test.
3. Face counts and descents. For every stop-1 shape that is simple or simplicial: the h-vector and
   g-vector. For the 29 groups of stop 3: how many elements have each number of descents and each
   length, against the fully ringed polytope and stop 1's degrees.

## Predictions

Designs
- D1. Every plane and 3-space built is a 2-design with the parameters in the JSON; in the projective
  ones any two lines of a plane meet in exactly one point.
- D2. Symmetry group sizes as in the JSON (16 structures).
- D3. 30 labelled triple systems on 7 points and 840 on 9; each count equals v! divided by the symmetry
  group size of one system, so each is unique up to relabelling.
- D4. Among orders 2 to 30: the prime powers are those in the JSON; the Bruck-Ryser test rules out
  exactly 6, 14, 21, 22, 30. (Order 10 is ruled out by a computer search, order 12 is open: from memory,
  recorded as labels, not tested.)

Matroids of mirrors
- M1. The characteristic polynomial is the product of (t - m) over stop 1's exponents, for every group
  built; so the number of regions equals the group order.
- M2. The sums of |Moebius number| over flats of each rank equal stop 3's counts of elements by
  fixed-space dimension.
- M3. Any two mirrors lie in exactly one rank-2 flat (the mirrors and rank-2 flats form a linear space).
- M4. Type A: flats of rank k number the Stirling number S(n+1, n+1-k), Bell numbers in total; the number
  of bases is (n+1)^(n-1) (Cayley's count of trees). Type B totals are the Dowling numbers in the JSON
  (less sure). H3 has 1, 15, 31, 1 flats by rank.

Face counts and descents
- F1. Dehn-Sommerville: the h-vector is symmetric for every simple and every simplicial shape in stop 1's table.
- F2. The g-theorem's conditions hold for each of them (g non-negative and an M-sequence).
- F3. For each of the 29 groups, the h-vector of the fully ringed polytope equals the number of group
  elements with 0, 1, 2, ... descents. For types A and B these are the Eulerian numbers in the JSON.
- F4. The number of elements of each length is the coefficient in the product of (1 + q + ... + q^(d-1))
  over stop 1's degrees d; there is one longest element, of length equal to the number of mirrors.

## Borrowed theorems

The fundamental theorem of projective geometry (symmetries of a plane over a field); Bruck-Ryser;
Orlik-Solomon and Terao on reflection arrangements; Zaslavsky (regions); Cayley's formula;
Dehn-Sommerville; the g-theorem (Stanley, Billera-Lee); Solomon's length formula.

## What would count as a failure

Any number in the JSON not reproduced, or any check failing. A check on no rows fails.
