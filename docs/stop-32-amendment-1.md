# Stop 32, amendment 1 (2026-12-11): which space "closed long ray" is

Registered after the first comparison with pi-base and before the comparison it asks for.

## What I had seen when writing this

- The whole build of stop 32 had run (G1 to G6 as predicted, on the build's printed output; the judge had not
  yet been run).
- The first comparison of my table with pi-base (version 3e5220e8, downloaded today): 233 of the 234 cells
  decided, 4 disagreements, all four on the row "closed long ray": pi-base's space of that name (S000039) is
  compact and Lindelof and is neither first countable nor path connected; my row says the opposite of each.
- pi-base's definitions of its three long rays (their descriptions only, not their properties): "Long ray"
  (S000038) is omega_1 x [0,1) in the lexicographic order; "Closed long ray" (S000039, alias "Extended long
  line") is its one-point compactification; "Open long ray" (S000153) is S000038 less its first point.
- I had not seen any property pi-base states or derives for S000038.

## What was wrong

G7 says "each space matched by name". My row "closed long ray" was written for omega_1 x [0,1) with the
lexicographic order, the space Wikipedia's article on the long line calls the closed long ray (to be
source-checked), and the row itself says so: it is marked not compact. pi-base gives that name to a
different space, the compactification. The prediction did not define the space; that is my omission.
G7 as committed stands as FAILED: matched by name, 4 cells disagree and I allowed 2.

## G7b (new)

With "closed long ray" matched to the space of the same definition, pi-base's "Long ray" (S000038), and the
17 other spaces matched as before: at least 150 of the 234 cells are decided, and at most 2 of the decided
cells disagree with the table as committed. No cell of the table is changed.
