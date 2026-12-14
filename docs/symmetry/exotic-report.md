# Type B and Kato's exotic Springer theory: report

2026-12-14. Michael chose four directions in order; this is the fourth.

**Records**
- **Three registrations, each committed before its check ran:**
  - docs/symmetry/exotic-predictions.md (5fa979f): X1 to X4;
  - exotic-predictions-2.md (b06525d): X4′ and X5, after X4 was found to be a faulty test;
  - exotic-predictions-3.md (cbd05be): X6, a rule read off the second run and tested on new shapes.
- **Theory:** scripts/exotic_springer.jl (Julia 1.13.5, Chevie.jl 0.1.16), about 15 seconds. Outputs data/symmetry/exotic_springer.json
  and exotic_classes.json. A rerun gave identical output.
- **Comparisons:**
  - scripts/exotic_compare.py: exotic_checks.json (X1 to X4);
  - exotic_characters.py: exotic_characters.json and its run log (X4′, X5);
  - exotic_rule.py: exotic_rule.json (X6).

## Result: 6 of 7 held, and the one failure was a faulty test

| | Check | Result |
|---|---|---|
| X1 | control: the exotic Green functions | held: for n = 3 to 8 every entry is a polynomial with nonnegative integer coefficients. The orbit with b = 0 gives the trivial character in degree 0, the orbit with b = n² the coinvariant algebra |
| X2 | the n-cubes are the exotic fibres over (∅, (n)) | **held** for the cubes of dimension 3, 5, 6, 7 and 8, with full graded characters for 3, 5 and 6. The tesseract, built from B4, is matched the same way under X4′ |
| X3 | every type-B shape has an exotic orbit with its Hilbert series | **held**: 127 of 127, including all 70 that match neither SO(2n+1) nor Sp(2n) (stage 4). 114 match one orbit and 13 match two |
| X4 | full graded characters from stage 2's records | **failed as a test**: stage 2 named representations by fake degrees, which collide in W(B_n) (67 of 87 shapes affected) |
| X4′ | full graded characters, computed directly | **held**: all 87 shapes with n ≤ 6. In the 48 whose layers reach the top, the top layer is a single irreducible ξ, once, and every character in every layer equals the exotic fibre's over ξ. The other 39 agree with one exotic orbit on every computed layer. Each shape agrees with exactly one orbit |
| X5 | with no zero block, the orbit is (∅, ν) | held: 43 of 43 |
| X6 | the block rule, out of sample on B7 and B8 | **held**: 40 of 40 (Hilbert series) |

The characters were decomposed with Chevie's table of W(B_n). The multiplicities rounded to integers within 9·10⁻¹⁶. The class
convention (α.β: positive cycles α, negative cycles β) was fixed by the reflection character's values.

## What was found

**The type-B Garsia–Procesi statement, as tested here.** For every type-B Wythoffian polytope tested, the graded functions on
the corners have this character:

    Σ_j q^{b_j} P_{ξ,j}(q) χ_j

as a graded W(B_n)-module. Here P is the solution of Chevie's Lusztig–Shoji equation in its exotic form: one series holding every
character, each b-value the fake degree's lowest degree, and blocks by b-value. These are Shoji's Kostka functions for double
partitions. Kato and Achar–Henderson identify them with the Green functions of Kato's exotic nilpotent cone (from memory; not
re-derived here). So the corners carry the cohomology of an exotic Springer fibre.
- Ordinary Springer fibres of SO(2n+1) and Sp(2n) fail in 70 of the 127 shapes. The exotic ones match in all.
- Tested on full characters for all 87 shapes with n ≤ 6, and on Hilbert series for all 127 with n ≤ 8.

**Which orbit.** Write ν for the block sizes of the nonzero coordinate values of the base corner, and z for the size of the zero
block. Then

    ξ = (λ, μ),  λ = (z) ∪ {min(ν_i, z)},  μ = {ν_i − z : ν_i > z}.

- **The rule in words.** Each block gives z of its size to λ and the excess to μ; the zero block adds the part z to λ.
- **Examples:**
  - the n-cube (ν = (n), z = 0) gives (∅, (n)), whose corner ring has character Σ_k q^k χ^{((n−k),(k))};
  - the cross-polytope (ν = (1), z = n − 1) gives ((n − 1, 1), ∅);
  - B6 ringed at node 2 (ν = (5), z = 1) gives ((1, 1), (4)).
- The rule was read off n ≤ 6, then held on all 40 shapes of B7 and B8.

## Fact and assumption

**Computed and checked here:**
- the Lusztig–Shoji solution with exotic data;
- the corners' graded characters;
- the agreement.

**Taken from the literature, from memory, not checked here:**
- that this solution is the exotic Green function, so the cohomology of Kato's exotic Springer fibres (Kato 2006, arXiv
  math/0607478; Achar–Henderson 2008; Shoji's Kostka functions);
- Kato's link with Sp(2n) in characteristic 2 (arXiv 0801.3707), which our computation did not use.

**Not found in a short search:**
- a statement that type-B orbit coordinate rings are exotic Springer fibres;
- the block rule.

The nearest work seen is D. Kim's 2019 preprint on total Springer representations in characteristic 2 and the exotic case.

## What it means

Stage 3 showed type A's corners are Springer fibres, and stage 4 showed the ordinary theory fails in types B and D (proved, by
Carrell's theorem, for D and E). Type B now has its own answer:
- the exotic theory, which Kato built to resemble type A, gives the corners' graded rings exactly, in every shape tested;
- with it, the order of the type-B ladder's layers has the same source as type A's: an exotic Springer fibre for each shape.

**Possible next steps:**
- a proof (an exotic Carrell theorem with surjective restriction would give it);
- the same question for type D, where no exotic theory is known to us;
- the stage-2 late copies in type B, which this predicts.

## Reproduce

    JULIA_DEPOT_PATH=~/.local/opt/julia/depot julia scripts/exotic_springer.jl data/symmetry/exotic_springer.json data/symmetry/exotic_classes.json
    uv run python scripts/exotic_compare.py
    OMP_NUM_THREADS=2 uv run python scripts/exotic_characters.py      # about 2 minutes on two cores
    uv run python scripts/exotic_rule.py

## Update: the proof attempt (docs/symmetry/exotic-proof-report.md)

- **Proved for every shape whose base corner has no zero coordinate** (the short node ringed): the corners' graded ring is
  H̃_ν[X + qY; q²]. The ring splits as squarefree sign monomials times type A's Garsia–Procesi ring in the squares.
- **That equals the exotic row (∅; ν)** exactly for every ν with n ≤ 9 (93 rows). So for those shapes the statement here is proved
  for n ≤ 9, whatever the number of corners.
- **Shapes with a zero block** reduce to point sets of squares (Proposition T2). The extreme terms agree with Achar–Henderson's
  formulas, but the middle terms are open.

## Update: part 2 of the proof attempt (docs/symmetry/exotic-proof-2-report.md)

- **No zero coordinate: proved for every n.** T1 combined with Liu–Shoji's Lemma 3.4 (on Achar–Henderson's Proposition 5.8). Checked
  exactly to n = 10.
- **Zero blocks: computed exactly for all 56 ring sets with n ≤ 6,** 12 of them beyond the catalogue.
  - One formula covers every shape: Frob = Σ g^ξ_{θ;ψ}(q²) H̃_θ[X; q²] H̃_ψ[qY; q²], with Achar–Henderson's generalised Hall
    polynomials.
  - For every n, the zero-block case is now a type-A statement about the orbit harmonics of unions of orbits.
- **The geometry is now cited, not recalled.** The bridge to Kato's exotic Springer fibres was proved by Shoji–Sorlin and by Kato.
  Shoji's conjectured type-B graded modules (Achar–Henderson's Conjecture 6.5, settled per the abstract of Kato's 2024 paper) have
  these same characters. Whether the corners' rings
  are those modules was not checked.

## Update: part 3 (docs/symmetry/exotic-proof-3-report.md)

**The type-B statement is a theorem.** For every type-B Wythoffian polytope and every n, the corners' graded ring is Shoji's module
ℂ[x]/Ann(V^ξ), with the exotic Springer row as its character.
- When there is a zero block this rests on Kato's proof of Shoji's conjecture. Without it, the statement is proved when there is no
  zero block, and computed for every shape with n ≤ 6.
- The block rule is explained twice:
  - where the root-product polynomial f_ξ fits into the corners (Lemma L);
  - the zero coordinates are the Jordan block that the vector generates (identity (I)).
