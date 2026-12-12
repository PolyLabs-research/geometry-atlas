# Stop 51 report: information and communication, circuits

2026-12-12. Predictions: docs/stop-51-predictions.md (commit d6b8c08, before any code). Amendment 1:
docs/stop-51-amendment-1.md (commit 4b53d1b, after the first judge, before the amended run).
Verdicts: data/coding/judge.json. Sources: docs/sources.md rows 1031 to 1050.

## Result

6 of 7 held, counting the amendment. I6 FAILED and is kept: Lovasz's theta came out right to about 1e-8 but I had
promised 1e-9, and my minimiser (scipy's bounded Brent method) stops early at the kink where the minimum sits
(cycle 5: 2.236067991 against sqrt 5 = 2.236067977). The independence numbers in I6 all held. Amendment 1 (I6b),
the same quantity by ternary search, held with the largest error 5e-15 (imprecision 41).

| | Prediction | Result |
|---|---|---|
| I1 | Hamming codes n = 3, 7, 15: perfect, MacWilliams weights; the Fano plane = stop 5's PG(2,2), 168 symmetries; PG(3,2)'s 35 lines | held (8) |
| I2 | Golay codes: weights, perfect, S(5,8,24) and S(4,7,23) | held (6) |
| I3 | E8 by Construction A: shells 240, 2160, 6720 = stop 7; the 240 = stop 1's 8d-0011 | held (4) |
| I4 | Ball volumes that are powers of 2: only (23, 3) and (90, 2) for t >= 2 | held (2) |
| I5 | Capacities by Blahut-Arimoto; Hamming code's block error | held (13) |
| I6 | Lovasz theta to 1e-9; independence numbers; the pentagon's Shannon capacity | FAILED (10) |
| I6b | Amendment 1: theta by ternary search | held (9) |

What each check is worth. I1 and I2 build every codeword and check perfectness over every word (all 32,768 for
length 15) or by distinct syndromes (Golay's 2,048), and every 5-set of 24 places (42,504) for the Steiner system. I3
enumerates the 5.8 million integer vectors in a box. I4 scans 9,000 parameter pairs exactly. I5's Blahut-Arimoto
stops when its upper and lower bounds meet within 1e-13. I6's independence numbers are exhaustive.

## What was built (data/coding/)

- hamming (3), golay (2), perfect_parameters (2), channels (11), hamming_block_error (2), lovasz_theta (9);
  build_log.json holds the Fano plane, the Steiner checks, Construction A's shells and inner products.

## The pieces, in plain terms

- A binary code is a chosen set of corners of a high-dimensional cube; errors move a word to a nearby corner. Hamming's
  codes pick corners so that the balls of radius 1 around them fill the cube exactly with no overlap (perfect). The 7
  codewords of length 7 with three ones are the 7 lines of the Fano plane, stop 5's smallest projective plane.
- Golay's code of length 23 does the same with balls of radius 3: 4,096 words times 2,048 corners per ball = 2^23.
  Its extension to 24 contains 759 words of weight 8 that cover every choice of 5 of the 24 places exactly once.
- Construction A: integer vectors whose parities spell a codeword of the extended Hamming code, scaled, form the E8
  lattice: 240 nearest neighbours, arranged exactly like stop 1's 240-corner shape.
- A perfect code needs its ball size to be a power of 2; up to length 1,000 and radius 10 that happens beyond the
  Hamming family only at length 23 (Golay) and length 90 (where it is known that no code exists).
- Channel capacity: the most information per use a noisy channel can carry. Computed by Blahut and Arimoto's iteration
  for three channels, it matches the formulas; the Z-channel is best used sending 1 a bit less than half the time.
- Lovasz's theta bounds how many signals can be sent without confusion. For the pentagon it is sqrt 5, and two uses of
  the channel already achieve 5 = (sqrt 5)^2 safe pairs, so sqrt 5 is exactly the capacity.

## Joins to earlier stops

- Stop 5: PG(2,2) (the relabelling is the identity: both were built on the nonzero vectors of GF(2)^3) and PG(3,2)'s
  35 lines. Stop 7: E8's shells. Stop 1: the 240-corner shape 8d-0011. Stop 49: the Platonic independence numbers.
  Stop 43 used the same lattices' shells as designs.

## Not predicted, read from the data

- The Z-channel's best input sends 1 with chance 0.456, 0.421, 0.400 at p = 0.1, 0.3, 0.5, and the symmetric and erasure
  channels' best inputs are exactly 1/2.
- Theta exceeds the independence number by 0.708 on the icosahedron and 0.541 on the dodecahedron; on the tetrahedron,
  octahedron and cube they are equal, so there theta settles the Shannon capacity (1, 2, 4).

## Limits

1. Hamming codes only to length 15 checked word by word; the Golay code's symmetry group (M23, M24) not computed.
2. Construction A only for E8; the Leech lattice from the Golay code not built.
3. Perfect parameters scanned to length 1,000 and radius 10 only.
4. Theta computed through symmetry (one parameter), valid for edge-transitive graphs only.
5. Not found in a source (rows 1032, 1034, 1043, 1046, 1048, 1050): the MacWilliams step, PG(3,2) in the Hamming code,
   the erasure capacity, the block-error formula, the theta formula for symmetric graphs, the Platonic theta values.
   All are covered by computation.

## Reproduce

    uv run python -m atlas.stop51.build   # about 5 seconds; needs the data of stops 1, 5, 7 and 49
    uv run python -m atlas.stop51.judge
