# The ladder, stage 4: Springer fibres beyond type A. Predictions

2026-12-14. Michael: "1,2 then 3", then "Yes, install" (Julia and Chevie.jl, for Green functions). Written before the Springer data
was compared with any measured layers.

## Where this comes from

Stage 3 showed that in type A the graded corners of a polytope are the cohomology of a Springer fibre (Garsia–Procesi). Whether
this holds in other types is the question here. The literature, checked 2026-12-14, says the following.

- **Carrell's theorem.** Carrell, "Orbits of the Weyl group and a theorem of DeConcini and Procesi", Compositio Math. 60 (1986),
  Theorem 1, holds for every type.
  - Take x₀ with stabilizer W_J, and u regular unipotent in the Levi L_J.
  - There is a W-equivariant map from the graded corners Gr C[W·x₀] onto the image of H*(B) in H*(B_u).
  - It is an isomorphism exactly when the restriction H*(B) → H*(B_u) is surjective.
  - The image is invariant under the component group A(u). So if A(u) acts nontrivially on H*(B_u), the two cannot be isomorphic.
- **Known failures:**
  - B2/C2, the case I found by hand;
  - the class (3,3) in Sp6, which fails even though its centralizer is connected (Kumar–Procesi 2012, after Sommers).
- **Hoang, Krylov and Matvieievskyi** (arXiv:2410.20512, App. B) give necessary conditions for classical types and conjecture
  that they are also sufficient. I do not know their partition conditions in detail.
- **Types E and F:** nothing beyond Carrell was found.

## Seen before this file

The top degrees of six E6 shapes and six D5 shapes, compared by hand with Springer-fibre dimensions:
- all six E6 shapes match;
- D5 matches in five, and misses for rings 1, 2, 4 (top degree 8, fibre dimension 7).

Also seen, while validating the Chevie export:
- the full Springer Hilbert series of D5 with rings 2, 4 (equal to its layers) and with rings 1, 2, 4;
- the cube and the octahedron as SO7 and Sp6 classes;
- A3.

## What is measured

**Springer side (theory only).** scripts/springer_export.jl, run with Julia 1.13.5 and Chevie.jl 0.1.16, writes
data/symmetry/springer_predicted.json, committed with this file. For every catalogue construction of a Weyl group it gives:
- the class of the regular unipotent of the Levi L_J, matched by Chevie's Bala–Carter labels and standard_parabolic_class;
- that class's Springer-fibre dimension and component group;
- the graded multiplicity of every irreducible character in H*(B_u)^{A(u)}, as q^{dim B(χ)}·P_{χ,(u,1)}(q) from the ICC table;
- their Hilbert series.

The conventions were checked on A3 against stage 3's Kostka–Foulkes polynomials. B_n is done both as SO(2n+1) and as Sp(2n),
and F4 in both orientations.

**Measured side.** Stage 1's layer dimensions (data/symmetry/ladder_shapes.parquet).
- A shape **matches** if its layer dimensions equal the Springer Hilbert series:
  - in full, if the shape is saturated;
  - up to its top computed layer, if not.
- "A(u) acts trivially" means the invariant part has full dimension: the Hilbert series at q = 1 equals the number of corners.

Scope: the 356 Weyl-group shapes (A 155, B 127, D 31, E 34, F4 9). The 17 H3/H4 shapes are left out, since those groups have no
Springer theory.

## Predictions

**S1 (control: type A).** All 155 type-A shapes match. This is Garsia–Procesi, confirmed by representation in stage 3.

**S2 (simply-laced types: the component group decides).** In types D and E (E6, E7, E8), every shape whose class has A(u) acting
trivially on H*(B_u) matches.
- For E7 and E8 this is a prediction about a case nobody seems to have studied.
- For type D, Hoang–Krylov–Matvieievskyi's partition conditions may add exceptions.
- Any shape with trivial A(u) that does not match is a counterexample to the plain component-group criterion. Each will be
  listed with its class.
- Held if there are no exceptions.

## Read, not predicted
- Types B/C: for each shape, whether the SO(2n+1) class, the Sp(2n) class, both or neither match.
  - The cube is expected to match neither: Sp6 (3,3) is not surjective, and SO7 (3,3,1) has A(u) acting nontrivially.
  - If a simple rule picks the matching group, it will be stated.
- F4: the same in both orientations.
- How many shapes have A(u) acting nontrivially, by type.
- Where a shape fails to match, the first degree at which the Hilbert series differ.

## Amendments
Allowed only before the comparison is run, and recorded here with their reason.
