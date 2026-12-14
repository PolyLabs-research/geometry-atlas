# The ladder, stage 4: Springer fibres beyond type A. Report

2026-12-14. Michael: "1,2 then 3", and yes to installing Julia and Chevie.jl.

- Predictions: docs/symmetry/ladder4-predictions.md, commit ab1ec38. They were registered together with the Springer data, before
  any comparison.
- Theory side: scripts/springer_export.jl, run with Julia 1.13.5 and Chevie.jl 0.1.16, about 2 minutes. Its input comes from
  scripts/springer_needed.py, and its output is data/symmetry/springer_predicted.json.
- Comparison: scripts/ladder4_compare.py writes data/symmetry/ladder4_shapes.parquet (492 rows: one per shape and group variant)
  and ladder4_checks.json.
- The Chevie conventions were fixed on A3 against stage 3. The trivial local system has to be found by its character, because
  Chevie lists the sign character of S2 first.

## Result: 1 of 2 held

| | Check | Result |
|---|---|---|
| S1 | type-A shapes: measured layers = Springer Hilbert series (control) | held in 155 of 155 |
| S2 | types D and E: if the component group acts trivially, the layers equal the Springer Hilbert series | **failed in 21 of 56** |

**What S2's failure proves.** By Carrell's theorem (Compositio 1986), the graded corners map onto the image of H*(B) in H*(B_u),
isomorphically exactly when the restriction H*(B) → H*(B_u) is surjective. That surjectivity does not depend on the corner
chosen. So every mismatch proves that the restriction is not surjective for that unipotent class, for every corner with that
stabilizer. This holds for prefix mismatches in unsaturated shapes too. The proofs rest on our layer counts, which are integers
with a smallest rank gap of 4·10¹⁰.

## Which classes the data say are (not) surjective

Classes listed are the regular unipotents of the shape's Levi. "Surjective?" means the Hilbert series match, which is consistent
with surjectivity but does not prove it, since we compare Hilbert series and not representations.

| type | non-surjective (proved; component group trivial) | Hilbert series match |
|---|---|---|
| E6 | D4, A4, A3+A1, A3 | D5, A5, A4+A1, 2A2+A1; prefix only: 2A2, A2+2A1, A2+A1 |
| E7 | A6, D5, A5′ | E6, D6, D5+A1; prefix only: A5+A1, A5″, A4+A2 |
| E8 | D7 (prefix) | E7 |
| D5–D8 | (4,4,1,1), (4,4,1,1,1,1), (6,6,1,1), (5,5,2,2), (6,6,2,2) | (5,5), (3,3,2,2), (2,2,2,2,1,1), (6,6), (4,4,2,2), (3,3,3,3), (7,7), (8,8); prefix only: (2,2,1⁶), (2⁶), (4,4,3,3) |

In addition, the 9 type-D shapes whose component group acts nontrivially are all non-surjective, as Carrell requires.

I found nothing in the literature on surjectivity in types E and F, so the E6, E7 and E8 entries may be new. That is a
literature search, not a certainty.

**A pattern in type D (an observation, small sample).** With trivial component group, the class matches exactly when consecutive
distinct parts of its Jordan type differ by at most 2:
- (4,4,2,2) matches;
- (5,5,2,2) and (4,4,1,1) do not.

Hoang, Krylov and Matvieievskyi (arXiv:2410.20512, App. B) conjecture partition conditions for classical types. This pattern
should be compared with them.

## Types B/C and F4 (read)

- **B_n as SO(2n+1) or Sp(2n).** 57 of the 127 shapes match at least one form: Sp only 32, SO only 15, both 10.
  - 70 match neither, including every n-cube from the cube up.
  - So the plain Springer picture fails for most type-B polytopes. Kato's exotic Springer fibres are the candidate theory there.
    Saunders–Wilbert (Transform. Groups 2020) show that one exotic fibre has cohomology C[X₁..X_n]/(X_i²). That ring is the
    n-cube's graded corners (the matching of representations is inferred, not checked).
- **F4 in its two orientations.**
  - Both match: 4d-0026, 4d-0027 and the omnitruncated 24-cell.
  - One matches: 4d-0017, 4d-0029, 4d-0030.
  - Neither: the 24-cell, 4d-0021, 4d-0022.

## The late copies outside type A

Stage 2 found 114 late copies outside type A in Weyl groups (B 64, D 32, E 16, F4 2). Of these, 69 lie in shapes whose layers match
Springer's Hilbert series (B 35, D 18, E 14, F4 2), so Springer theory is the candidate explanation for them. The other 45 lie in
shapes where it cannot be: neither form of the group gives the right layers. A representation-by-representation check of the 69
was not done.

## What it means

- Garsia–Procesi's theorem is special to type A. In every other type the graded corners of a polytope equal the cohomology of a
  Springer fibre only for some Levis.
- Where the restriction from the flag variety fails to be onto, the graded corners are something else. They still map onto that
  image, but with a kernel and a matching gap.
- The polytope data turn this into a list: for each catalogue Levi in types D and E, whether the restriction is onto, proved
  where it is not.

## Fact and assumption

- **Exact:** the Chevie data (integer polynomials) and our layer counts (integers).
- **Assumed from the literature:**
  - Carrell's theorem;
  - the identification of each Levi's regular unipotent class through Chevie's Bala–Carter labels.
- **Not done:**
  - the representation-level comparison;
  - the exotic theory for type B;
  - checking the type-D pattern against Hoang–Krylov–Matvieievskyi's stated conditions.

## Reproduce

    uv run python scripts/springer_needed.py > needed.json
    julia scripts/springer_export.jl needed.json data/symmetry/springer_predicted.json   # Julia + Chevie.jl, about 2 minutes
    uv run python scripts/ladder4_compare.py
