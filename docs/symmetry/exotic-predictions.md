# Type B and Kato's exotic Springer theory: predictions

2026-12-14. Michael chose four directions in order; this is the fourth, "type B exotic Springer". Written before any code for this
step was run.

## The question

**Background.**
- Stage 3: in type A, the graded functions on the corners of a shape are the cohomology of a Springer fibre (Garsia–Procesi).
- Stage 4: in type B this fails for both natural groups. 70 of the 127 type-B shapes, every n-cube among them, match neither
  SO(2n+1) nor Sp(2n). By Carrell's theorem the corners' graded ring is the image of H*(B) in the Springer fibre's cohomology,
  and for these shapes that map is not onto.

**Kato's exotic nilpotent cone.**
- Kato (arXiv math/0607478, 2006) defined an exotic nilpotent cone for Sp(2n), with a Springer correspondence for W(C_n) = W(B_n)
  that is **bijective, with no local systems**, "with a similar flavor to type A".
- Its orbits are labelled by bipartitions (λ, μ) of n.
- His deformation paper (arXiv 0801.3707) links it to Sp(2n) in characteristic 2.

**The hypothesis tested here:** the type-B corners' graded rings are cohomologies of exotic Springer fibres, a type-B
Garsia–Procesi.

## What will be computed

**Theory: the exotic Green functions, by Chevie's Lusztig–Shoji solver.**
- The decomposition ᵗPΛP = Ω, as in Chevie's ICCTable, with:
  - W = W(B_n), n = 3 to 8;
  - one Springer series containing every character;
  - each character's b-value equal to the lowest degree of its fake degree, the b-invariant 2n(λ) + 2n(μ) + |μ| for (λ, μ);
  - blocks grouped by b-value.

  This is the setting in which Shoji's Kostka functions for double partitions are defined. Kato and Achar–Henderson identify these,
  as recalled from memory, with exotic Green functions.
- The graded multiplicity of the character χ_j in H* of the fibre over the orbit labelled by χ_i is q^{b_j}·P[i, j], as stage 4
  used for the ordinary case.

**Data.**
- Stage 4's measured Hilbert series (dimensions per layer) for all 127 type-B catalogue shapes.
- For the shapes in stage 2's scope (B3 to B6), the full graded characters: each representation's copy layers, the representation
  named by its fake degrees.

## Predictions

**X1 (control: the exotic solver).** For n = 3 to 8, every entry of P is a polynomial in q with nonnegative integer coefficients.
The orbit with b = 0 has cohomology the trivial character in degree 0. The orbit with b = n² has cohomology the coinvariant algebra
(every character χ with graded multiplicity its fake degree).

**X2 (the n-cubes).** For every n-cube in the catalogue, n = 3 to 8, the graded character of the corners,
Σ_k q^k χ^{((n−k),(k))}, equals the exotic fibre's over the orbit (∅, (n)). The bipartition convention: the second partition
carries the sign of the reflections in the coordinate hyperplanes.

**X3 (Hilbert series, all 127).** Every one of the 127 type-B shapes has at least one exotic orbit whose Hilbert series equals the
measured one. That includes all 70 that match neither SO nor Sp.

**X4 (full graded characters, B3–B6).** For every type-B shape in stage 2's scope, the top layer carries a single irreducible
character ξ, and the whole graded character of the corners equals the exotic fibre's over the orbit ξ.

## Read, not predicted

- The rule from the shape's ring set (block sizes ν of the nonzero coordinate values, size z of the zero block) to the orbit ξ.
- How many orbits match each Hilbert series.
- Literature: whether this statement is known, for Kato's or Achar–Henderson's fibres, or as orbit harmonics in type B.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
