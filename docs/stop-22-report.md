# Stop 22 report: quantum theory

2026-12-11. Predictions: docs/stop-22-predictions.md (commit 8375f95, before any code).
Verdicts: data/quantum/judge.json. Sources: docs/sources.md rows 391 to 421.

## Result

6 of 6 held, on the first run of the build and of the judge. No amendment.

| | Prediction | Result |
|---|---|---|
| U1 | Spin matrices and their products; 120 quaternions as 60 rotations; products of su(3); Pauli and Dirac algebras | held (36 rows) |
| U2 | Levels of the Coulomb potential, the oscillator and a screened potential; so(4) and su(3) behind the shells; virial theorem | held (50) |
| U3 | Bell's inequality (2 against 2 sqrt 2), Mermin's (2 against 4), the magic square (no assignment) | held |
| U4 | Pauli operators on 2 and 3 qubits as a finite geometry; symplectic groups; stabiliser states | held |
| U5 | Codes on 5, 7 and 4 qubits: dimensions, distances, weights; Steane's code on the Fano plane | held (3) |
| U6 | Bloch vector = Hopf map; the solids of stop 1 and the stabiliser states as designs | held (7) |

What each check is worth. The specific numbers that could have failed one by one: the su(3) multiplicities
(U1 d); the split of the screened levels, predicted from a hand estimate of 1.0e-3 and found at 1.03e-3 (U2 d);
the counts 10, 6, 315, 135 and 6, 60, 1,080 (U4); the two weight tables I had derived by hand (U5); the
strengths 2, 3, 3, 5, 5, the strength 3 of the stabiliser states and the overlap counts 12, 32, 15 (U6).
The rest is textbook quantum mechanics (U1 a to c, U2 a to c and e, U3): what those test is the tools,
and the joins to stops 1, 3, 5, 15, 20 and 21.

Before the build (after the predictions were committed) the self-test showed only that the tools work:
the differentiation matrix and quadrature weights on polynomials, that the commutation rule over the
field with 2 elements agrees with the actual matrices for all pairs of two-qubit operators, and that the
spin-1/2 matrices are half the Pauli matrices. No predicted number was seen.

## What was built (data/quantum/)

- spins (8), clebsch_gordan (21), su3_products (5), clifford (2).
- radial_levels (33), shells (11), so4_shells (6).
- bell (3).
- pauli_geometry (2), pauli_lines_2_qubits (35).
- codes (3). designs (7).

## The pieces, in plain terms

Spin. The matrices of spin j satisfy the rotation algebra, and two spins combine into every total from
their difference to their sum, once each. A spin-1/2 state turned through a full circle comes back with
a minus sign, so each rotation of space is given by two matrices: the 120 quaternions of stop 10 are the
60 rotations of stop 1's icosahedron, each twice. For the quarks' su(3), three triplets combine into
1 + 8 + 8 + 10, with Casimir values in stop 3's table.

Hidden symmetry. A radial equation was solved numerically for each angular momentum. With the Coulomb
potential the level depends only on n: shell n holds l = 0 to n - 1, n^2 states, the number of harmonics
of degree n - 1 on the 3-sphere of stop 20. The reason is a rotation symmetry in four dimensions; in its
representation of dimension n^2 the squared operators add up to n^2 - 1, the 3-sphere's eigenvalue. With
the oscillator the shells have 1, 3, 6, 10 states, the dimensions of stop 3's representations of su(3).
Screen the Coulomb potential and the coincidence goes: 2s falls below 2p by 0.00103, and 3s < 3p < 3d.

Bell. Any assignment of definite values gives the combination of four correlations at most 2; the
singlet state gives 2 sqrt 2 = 2.828. For three particles the bound is 2 and the quantum value 4. For
Peres and Mermin's nine operators no assignment of values satisfies the six product rules at all.

The geometry of Pauli operators. Up to phase, the operators on n qubits are the non-zero vectors over
the field with 2 elements, and "commute" is a bilinear form. For 2 qubits the 15 operators and the 35
triples {a, b, ab} are exactly the points and lines of stop 5's projective space PG(3,2); 15 of the lines
are commuting. Inside these sit 10 magic squares and 6 complete sets of 5 unbiased bases. The maps that
keep the commutation rule number 720 (the order of stop 1's group A5, the symmetric group on 6
letters) and, for 3 qubits, 1,451,520, half the order of stop 1's group E7.

Codes. A code is a set of commuting operators; its code space is where they all equal +1. The 5-qubit
code tells apart all 15 one-qubit errors. Steane's 7-qubit code is the Fano plane of stop 5: its
operators sit on the complements of the 7 lines, and the lightest operators that act on the encoded
qubit are X, Y or Z on a line.

Qubits and solids. The states of a qubit form a sphere, and the map onto it is stop 21's Hopf map. Put
states at the corners of a regular solid: the more symmetric the solid, the better the set imitates all
states: averages of overlaps agree with the uniform ones up to power 2 for the tetrahedron, 3 for the
octahedron and cube, 5 for the icosahedron and dodecahedron. The 60 and 1,080 stabiliser states do so up
to power 3.

## Joins to earlier stops

- Stop 1: the icosahedron and four other solids; the orders of the groups H3, A5, E7.
- Stop 3: Casimir values of su(2) and su(3) and the dimensions 1, 3, 6, 10. Stop 5: the 35 lines of
  PG(3,2) and the 7 lines of the Fano plane. Stop 10: the 120 quaternions.
- Stop 15: the Clifford algebras with 3 and 4 generators. Stop 20: the 3-sphere's multiplicities and
  eigenvalues. Stop 21: the Hopf map.

## Not predicted, read from the data

- Of the 15 commuting triples of two-qubit operators, 12 multiply to +1 and 3 to -1.
- From one three-qubit stabiliser state the other 1,079 lie at overlap 1/2 (28), 1/4 (224), 1/8 (512)
  and 0 (315).
- Steane's code also tells apart all 21 one-qubit errors.
- The screened levels: 1s -0.4518, 2s -0.0818, 2p -0.0807, 3s -0.0194, 3p -0.0186, 3d -0.0169.
- Over 1,000 random choices of directions the largest eigenvalue of the Bell operator was 2.8278, just
  under the bound 2.8284.
- At power 6, where both fail, the dodecahedron (0.143004) is closer to the uniform value 0.142857 than
  the icosahedron (0.143333).
- The matrix taking the Hopf map to the Bloch vector is a reflection, not a rotation.
- The Coulomb levels came out to 5e-14 and the oscillator's to 4e-13.

## Limits

1. One particle, finite matrices, radial equations. No many-body problem, no scattering, no time
   evolution, no fields.
2. Bell tests on two fixed states; no general entanglement measures or density matrices.
3. Pauli geometry for 2 and 3 qubits; codes on at most 7 qubits; designs on at most 3 qubits.
4. The hydrogen atom's symmetry is shown through the model representation and the degeneracy of the
   computed levels; the Runge-Lenz operators themselves were not built on wave functions.
5. Dirac's equation only for a free particle.

## Reproduce

    uv run python -m atlas.stop22.build   # about 5 seconds; needs the data of stops 1, 3, 5, 15, 20
    uv run python -m atlas.stop22.judge
