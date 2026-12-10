# Stop 16 report: nonassociative rings and algebras

2026-12-10. Predictions: docs/stop-16-predictions.md (commit 65d0639, before any code).
Verdicts: data/nonassociative/judge.json. Sources: docs/sources.md rows 260 to 271.

## Result

5 of 5 predictions held.

| | Prediction | Result |
|---|---|---|
| L1 | The 26 classical algebras as matrices: stop 2's dimension, roots and Cartan matrix; Killing form = 2n, N - 2, 2n + 2 times the trace form | held |
| L2 | E6, E7, E8 from their lattices: dimensions 78, 133, 248; Jacobi identity; Killing form 24, 36, 60 times the Cartan matrix | held (Jacobi on every unordered triple, 2,970,878 in all) |
| L3 | Octonions: multiplicative norm, alternative, Fano plane, 168 non-associative triples; derivations of dimension 14 and rank 2 | held |
| L4 | Exactly 7 of 30 lattices of integral octonions are closed; Kirmse's is not; each has the 240 roots of E8 | held |
| L5 | Jordan algebras of dimensions 6, 9, 15, 27; derivations 3, 8, 21, 52; with multiplications 8, 16, 35, 78; the last two are F4 and E6 | held |

All five needed new computations whose outcome could have gone wrong; L4's count of 7 was the least certain.
The numbers of L3, L4 and L5 and five of L1's algebras were seen in a self-test of the tools after the
predictions were committed. For E8 the prediction promised 300,000 random triples; the build checked all.

## What was built (data/nonassociative/)

- classical_lie_algebras (26), lattice_lie_algebras (3), structure_constants (28,777 rows: every non-zero
  bracket of two basis elements, for 29 algebras).
- octonions (1), octonion_table (64), integral_octonions (30).
- jordan_algebras (4): the algebra, its derivations and the Lie algebra with multiplications added.

With this stop every one of stop 2's 31 types exists as an algebra, not only as a diagram: 26 as matrices,
E6, E7, E8 from their root lattices, G2 as the derivations of the octonions and F4 as the derivations of
the 27-dimensional Jordan algebra. (E6 appears twice: from its lattice, and acting on those 27 dimensions.)

## The pieces, in plain terms

Lie algebras. Take matrices and replace the product by XY - YX. The diagonal matrices act on the rest by
numbers; those numbers are the roots, and stop 2's diagram is read back from them. The Killing form, a
natural way to measure two elements against each other, comes out as a fixed multiple of trace(XY), and
that multiple is stop 2's dual Coxeter number (doubled for two of the four families).

E6, E7, E8 have no small matrices. They are built from the root lattice: one basis element per root, with
a rule of signs for the brackets. That the rule gives a Lie algebra is the Jacobi identity, checked here on
every triple of basis elements.

Octonions. Doubling the real numbers gives the complex numbers, doubling again the quaternions, once
more the octonions. Each doubling loses a law: order, commutativity, associativity. What survives is
the multiplicative norm. The seven imaginary units multiply along the seven lines of stop 5's plane with
7 points; three units not on a line never associate (168 ordered triples). The symmetries of the
multiplication form the 14-dimensional algebra G2.

Integral octonions. Which octonions deserve to be called whole numbers? Allowing halves in the pattern
of a Hamming code gives 30 candidate lattices, all of the shape of E8. Only 7 are closed under
multiplication, and the most natural-looking one (Kirmse's, 1924) is not among them.

Jordan algebras. For Hermitian matrices the product XY + YX stays Hermitian. Over the octonions this
works for 3 by 3 matrices and gives a 27-dimensional algebra. Its symmetries form F4 (dimension 52);
adding the multiplications by trace-free elements gives E6 (dimension 78), acting on the same 27
dimensions as stop 13's 27 lines.

| Hermitian 3 by 3 matrices over | reals | complex numbers | quaternions | octonions |
|---|---|---|---|---|
| dimension | 6 | 9 | 15 | 27 |
| derivations (dimension, rank) | 3, 1 | 8, 2 | 21, 3 | 52, 4 |
| with multiplications (dimension, rank) | 8, 2 | 16, 4 | 35, 5 | 78, 6 |

## Joins to earlier stops

- Stop 2: dimension, rank, number of roots, Cartan matrix and dual Coxeter number of all 31 algebras; the
  table of (dimension, rank) used to name G2, F4 and the others.
- Stop 3: the list of representation dimensions, which picks E6 among B6, C6, E6 (dimension 27) and C3 over B3 (14).
- Stop 5: the Fano plane. Stop 15: simple roots from a set of vectors. Stop 13: graph isomorphism search.

## Not predicted, read from the data

- The Killing form of the 78-dimensional algebra has 26 positive and 52 negative directions; of the 35-dimensional
  one 14 and 21; of the 16-dimensional one 8 and 8; of the 8-dimensional one 5 and 3.
- Between a root vector and its opposite the Killing form of E6, E7, E8 is -24, -36, -60 with these signs.
- The seven closed lattices are numbers 2, 3, 6, 7, 14, 23, 30 in the build's list of 30.

## Limits

1. G2 and F4 exist here as spaces of derivations found in floating point (singular values separate them
   cleanly: about 0.3 against 1e-14), with no table of whole-number brackets. Their names come from
   dimension and rank through stop 2's table, a borrowed classification.
2. The algebras over the octonions are the compact kind (negative definite Killing form for G2 and F4);
   the E6 found on the Jordan algebra is one real form among several.
3. The Jordan identity is checked on 100 random elements per algebra, not proved.
4. Nothing on Lie algebras that are not simple, on characteristic p, on superalgebras or Malcev algebras.

## Reproduce

    uv run python -m atlas.stop16.build   # under a minute; needs data/lie, data/harmonic, data/combinatorics
    uv run python -m atlas.stop16.judge
