# Stop 51: information and communication, circuits. Predictions

Written 2026-12-12 before any stop-51 code existed. Expected numbers: data/expected/stop-51.json. From memory and hand
reasoning; the numbers below were produced by a script, and I read its output before committing. Tables read in full and
used: stop 7's E8 shells (240, 2160, 6720 at norms 2, 4, 6), stop 5's geometries (PG(2,2): 168
symmetries; PG(3,2): 35 lines), stop 49's independence numbers of the Platonic graphs ({'tetrahedron': 1, 'octahedron': 2, 'cube': 4, 'icosahedron': 3, 'dodecahedron': 8}), stop 1's 240-corner
shape 8d-0011.

## What will be built

1. Hamming codes as sets of corners of the n-cube (n = 3, 7, 15).
2. The Golay codes, from the generator polynomial 1 + x^2 + x^4 + x^5 + x^6 + x^10 + x^11 (recalled).
3. The E8 lattice by Construction A from the extended Hamming code.
4. Lengths and radii for which a perfect code could exist.
5. Channel capacities by the Blahut-Arimoto algorithm; the Hamming code's error rate.
6. Lovasz's theta and the Shannon capacity of the pentagon; theta of the Platonic graphs.

## Predictions

- I1. The Hamming code of length 2^r - 1 (all words whose syndrome under the matrix of columns 1 .. n is 0), r = 2, 3, 4:
  2^(n-r) words, minimum distance 3, and perfect (each of the 2^n corners is within distance 1 of exactly one codeword).
  Weight counts (MacWilliams from the simplex code): n = 3: {0: 1, 3: 1}; n = 7: {0: 1, 3: 7, 4: 7, 7: 1}; n = 15: {0: 1, 3: 35, 4: 105, 5: 168, 6: 280, 7: 435, 8: 435, 9: 280, 10: 168, 11: 105, 12: 35, 15: 1}.
  Extended [8,4,4]: 1, 14, 1 at weights 0, 4, 8. The 7 weight-3 words of length 7 form a Steiner triple system,
  relabelled into stop 5's PG(2,2); the coordinate permutations keeping the code number 168 = stop 5's symmetries of
  PG(2,2). The 35 weight-3 words of length 15 cover each pair of coordinates once (2-(15,3,1), as PG(3,2)'s 35 lines).
- I2. Golay: g(x) divides x^23 - 1 over GF(2); the 4,096 words m(x) g(x) have weights 0: 1, 7: 253, 8: 506, 11: 1288, 12: 1288, 15: 506, 16: 253, 23: 1; perfect (the
  2,048 error patterns of weight <= 3 have 2,048 different syndromes, 4,096 x 2,048 = 2^23); with a parity bit the
  [24,12,8] code has weights 0: 1, 8: 759, 12: 2576, 16: 759, 24: 1; its 759 octads hold every 5 of the 24 places exactly once (S(5,8,24)), and the
  253 weight-7 words of length 23 every 4 of 23 places once (S(4,7,23)).
- I3. Construction A: L = (all integer vectors whose residues mod 2 form an extended Hamming word) / sqrt 2. Minimum norm 2,
  covolume 1, and 240, 2160, 6720 vectors of norm 2, 4, 6 (stop 7's E8). The 240 shortest have inner
  products with any one of them: 2 once, 1 56 times, 0 126 times, -1 56 times, -2 once, as stop 1's 8d-0011 (scaled to norm 2).
- I4. For 2 <= t <= 10 and 2t + 1 < n <= 1000, the ball volume sum_(i<=t) C(n, i) is a power of 2 only at (n, t) = (23, 3)
  (Golay) and (90, 2) (where no perfect code exists); for t = 1 exactly when n + 1 is a power of 2 (Hamming).
- I5. Blahut-Arimoto (to 1e-9 in capacity): binary symmetric channel 1 - H(p): 0.01: 0.919206864, 0.05: 0.713603043, 0.11: 0.500084042, 0.2: 0.278071905, 0.3: 0.118709101; erasure
  channel 1 - e: 0.1: 0.9, 0.3: 0.7, 0.5: 0.5; Z-channel (a 1 becomes 0 with chance p) log2(1 + (1-p) p^(p/(1-p))), best chance of sending 1
  1/((1-p)(1 + 2^(H(p)/(1-p)))): 0.1: (0.762848252, 0.456298), 0.3: (0.503691933, 0.421001), 0.5: (0.321928095, 0.4) (input to 1e-6).
  The Hamming [7,4] code with syndrome decoding on the symmetric channel fails a block with chance 1 - (1-p)^7 - 7p(1-p)^6
  (all 128 error patterns, to 1e-12): 0.01: 0.002031041635, 0.1: 0.1496944.
- I6. Lovasz's theta as the least largest eigenvalue of J + x A over x (enough for graphs whose symmetries move every
  edge to every other): odd cycles n cos(pi/n)/(1 + cos(pi/n)): 5: 2.236067977, 7: 3.317667207, 9: 4.360089581, 11: 5.386302912 (C5: sqrt 5);
  the strong square of the pentagon has independence number 5 (exhaustive), so its Shannon capacity is sqrt 5;
  Platonic graphs (from stop 1's corners): tetrahedron 1, octahedron 2, cube 4, icosahedron 3 sqrt 5 - 3 = 3.708204,
  dodecahedron 15 sqrt 5 - 25 = 8.541020 (to 1e-9), each at least stop 49's independence number (equal for the first three).

## Borrowed theorems

Hamming, MacWilliams; Golay, Steiner systems, the Mathieu groups; Construction A (Leech and Sloane); the sphere-packing
bound, Tietavainen and van Lint; Shannon, Blahut and Arimoto; Lovasz.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated; all else exact.
