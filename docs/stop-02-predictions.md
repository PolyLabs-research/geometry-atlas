# Stop 2: Lie groups, entered through root systems. Predictions

Written 2026-12-10 before any stop-2 code existed. Expected numbers: data/expected/stop-02.json.
Everything here is from memory of the literature. Nothing was looked up.

## What will be built

The new variable is root length. A Cartan matrix A (whole numbers, 2 on the diagonal,
A[i][j] = <root i, coroot j>) holds it; stop 1's diagrams cannot.

1. Every connected generalised Cartan matrix of rank up to 9, grown one node at a time from
   the finite ones, sorted by exact determinants: finite type (all principal minors positive)
   or affine type (determinant zero, all smaller principal minors positive). A pair of entries
   with product 5 or more already has a negative 2x2 minor, so this search has no label cap.
2. For each finite type of rank up to 8: all roots by reflection (whole-number coordinates),
   highest root, Coxeter numbers, centre, exponents, dimension of the Lie algebra.
3. Dimensions of the fundamental representations, by Weyl's formula.
4. The connected compact groups of each type: subgroups of the centre, up to diagram symmetry.
5. The real forms of each type (equivalently the irreducible symmetric spaces), from the
   affine diagrams and their marks, by Kac's rule for involutions.

Node order: A, B, C, D, F, G as in Bourbaki. E_n as in stop 1 (path 1..n-1, node n on node 3).
B_n: last root short. C_n: last root long. F4: roots 3, 4 short. G2: root 1 short.

## Predictions

Classification
- C1. Finite types per rank 1..9: 1, 3, 3, 5, 4, 5, 5, 5, 4, with the names in the JSON.
- C2. Affine types per number of nodes 2..9: 2, 6, 6, 9, 7, 8, 8, 8. Each equals a matrix built from a
  finite root system by adding minus the highest root, minus the highest short root, or (type B, and A1)
  minus twice the highest short root. None is left over.
- C3. Join with stop 1: the Coxeter diagram of every finite type, and of every affine type with 3 or more
  nodes, is a row of stop 1's groups table, and every stop-1 group with labels in {3, 4, 6} is reached.

Roots and algebras (31 types, rank 1 to 8)
- R1. Number of roots and of short roots as in the JSON. Roots = 2 x stop 1's reflection count.
- R2. Dimension = rank + number of roots: 78, 133, 248, 52, 14 and the classical formulas.
- R3. Coxeter number and dual Coxeter number as in the JSON.
- R4. Exponents read from root heights equal stop 1's exponents (from a Coxeter element) for every type.
- R5. Stop 1's group order = rank! x product of the highest root's coefficients x determinant of A.
- R6. Centre as in the JSON.

Representations
- F1. Fundamental representation dimensions as in the JSON (as multisets for E, F, G; by node for A to D).
  Weyl's formula at the highest root gives the dimension of the algebra.
- F2. Join with stop 1: the dimension is at least the vertex count of stop 1's polytope ringed at the
  same node, with equality for exactly 67 (type, node) pairs: all of A_n, the spin node of B_n, node 1 of
  C_n, nodes 1, n-1, n of D_n, the two 27s of E6, the 56 of E7.

Groups
- K1. Compact connected groups per type as in the JSON; 72 in all.

Real forms and symmetric spaces
- S1. The table of twisted diagrams (JSON, "twisted_table") is consistent: dimension of the big algebra minus
  dimension of the small one = (order - 1) x Weyl dimension of the small algebra's representation whose
  highest weight is the added root; and the sum of comarks of the twisted diagram = dual Coxeter number
  of the big algebra.
- S2. Non-compact real forms per type as in the JSON; 132 in all.
- S3. The 12 exceptional cases: fixed subalgebra and dimension of the symmetric space as in the JSON.
- S4. Spheres and hyperbolic spaces appear exactly once each in dimensions 2 and 4 to 16 (dimension 3 is
  missing because so(4) is not simple).
- S5. In every type the smallest fixed subalgebra has dimension equal to the number of positive roots,
  and exactly one real form attains it (the split form).

## Borrowed theorems (not checked here beyond these numbers)

Serre (Cartan matrix <-> Lie algebra); Weyl's dimension formula; centre = weights mod roots;
compact groups <-> subgroups of the centre up to automorphism; Kac's classification of finite-order
automorphisms; Cartan's link between involutions and real forms.

## What would count as a failure

Any number in the JSON not reproduced. Failures are reported, then looked into. The JSON is not edited after this commit.
