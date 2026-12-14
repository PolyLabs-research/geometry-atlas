# The ladder, stage 5: the purity puzzle. Report

2026-12-14. Michael: "1,2 then 3"; this is option 2.

- Predictions: docs/symmetry/ladder5-predictions.md, commit 02eb568, before any stage-5 code ran.
- Script: scripts/ladder5_data.py, 12 minutes on two cores under the heat guard.
  - It was run twice. The first run's table lost two columns (pyarrow takes the column list from the first row), so it was rerun
    with every row given every column.
  - The verdicts were identical in both runs, as the seeds fix them.
- Data:
  - data/symmetry/ladder5_results.parquet: one row per vibration, test and seed (1,056);
  - ladder5_checks.json;
  - ladder5_run.log.

## Result: both predictions failed, narrowly, and the exceptions are structure

| | Check | Result |
|---|---|---|
| P1 | with unequal ring values, all 89 vibrations blend (3 seeds) | **failed**: 258 of 267 profiles blend. Of the 9 that do not, 3 are undecided (energy beyond the computed layers) and 6 are 2 vibrations × 3 seeds that never touch one of their copy layers |
| P2 | with unequal edge weights, every carrier of those representations blends (3 seeds) | **failed**: 767 of 789 profiles blend. Of the 22 that do not, 15 are undecided (beyond the layers), 3 are a degeneracy that survives every weighting, 3 are a vibration that never touches one copy layer, and 1 is a threshold case |

**The main hypothesis held: purity is mostly a coincidence of the uniform shape.** Of the 89 pure vibrations, 86 blend as soon as
the corners move, for all three seeds. The smallest copy layer's share of the energy has a median of 0.3 percent when the
corners move (10th to 90th percentile: 0.007 to 1.3 percent) and 0.5 percent when the edges are reweighted (0.015 to 8 percent).
- The polynomial layers depend on where the corners are.
- The unit-weight Laplacian depends only on the graph.
- With all ring values and all weights equal, the two happen to line up. Move either and they mix.

## The exceptions (read)

- **E6 with rings 1, 2 and 5** (6d-0079): an 81-dimensional representation with five copies (layers 6, 7, 8, 8, 9).
  - Under every weighting, exactly one of its five vibrations has zero energy on layer 9: below 10⁻²⁸, which is numerical zero.
  - So that vibration is a common eigenvector of all three edge-orbit operators. Its shape does not depend on the weights, only
    its frequency does (16.4, 16.4 and 9.6 for the three seeds).
  - With unit weights it also stays off layer 9 when the corners move.
  - Some operator must commute with all three edge operators on this representation's copies. The group does not supply one.
- **E6 with rings 1 and 3** (6d-0081): its unit-weight vibration (a 20-dimensional representation, copies at layers 2 to 6) stays
  within degree 5 for every position of the corners. Under reweighting it blends fully, so it is the equal weights that keep it
  off layer 6.
- **F4 with rings 1 and 3** (4d-0027): a 16-dimensional representation shares an eigenspace with a 30-dimensional partner under
  every weighting, though the shared frequency moves with the weights.
  - That is a degeneracy no symmetry of the polytope explains. The F4 diagram flip maps this shape to a different one.
  - A combinatorial automorphism of the graph that is not an isometry would explain it. Not checked.
- **One threshold case** (6d-0085, seed 1): a vibration with 3·10⁻¹⁰ of its energy on the "missing" layer. That is far above
  numerical noise (10⁻²⁷), so it is genuinely mixed, but below the registered 10⁻⁸ line, so it counts against P2 as registered.
- **Undecided:** 18 profiles have energy above the computed layers (shapes at the degree cap).

The copy layers themselves never moved when the ring values changed (0 of 267). So stage 2's late copies are not an artefact of
the uniform corner.

## What it means

The uniform polytope (equal ring values, unit weights) is a special point where vibrations and polynomial layers line up more
than they have to, and that alignment is an accident. But not every exception is an accident. Two E6 shapes and one F4 shape have
structure that survives any choice of corners or weights:
- a joint eigenvector of all the edge operators;
- a vibration held to low degree;
- a degeneracy across representations.

These need an operator beyond the group. One candidate is a hidden graph automorphism; another is the larger Hecke algebra of the
orbit. That is a question for later.

## Reproduce

    OMP_NUM_THREADS=2 uv run python scripts/ladder5_data.py     # about 12 minutes on two cores
