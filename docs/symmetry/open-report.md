# Why the open shapes hold: report

2026-12-13. Predictions: docs/symmetry/open-predictions.md (commit 5543ea5, before any code). No amendment.
Data: data/symmetry/open_grid.parquet (grand antiprism, weight triangle step 1/60), open_coarse.parquet (step 1/20, with
convexity), open_curve.parquet (its symmetric drawings and their Izmestiev weights), open_samples.parquet (controls and 4D
orbits), open_checks.json. Script: scripts/open_data.py. The "starvation" read was added to the script after the registered run
and is labelled unregistered in the data.

## Result

7 of 7 held, but two were only partly tested:
- O6 held vacuously: none of the 1,200 weightings of the 4D orbits failed, so there was no failing pattern to look at. An
  unregistered follow-up then shows O6's idea was wrong (see below).
- O5's second half held vacuously: every slowest symmetric drawing on the coarse grid was convex, so "P implies a convex drawing"
  never met a non-convex case.

| | Check | Cases | Result |
|---|---|---|---|
| O1 | Wythoff controls (truncated icosahedron, truncated icosidodecahedron, 4d-0012): P at every weighting, ring weights positive | 600 | held |
| O2 | snub cube: a convex slowest drawing implies P | 200 | held |
| O3 | grand antiprism: at the Izmestiev weights of every convex symmetric redrawing, P holds and that drawing is the slowest | 90 | held |
| O4 | grand antiprism: every failure is the ring-against-ring pattern; P fails exactly where 8 x (joining weight) < smallest symmetric eigenvalue | 1,711 | held |
| O5 | grand antiprism: some weightings with a convex slowest drawing fail P (12 do); no P-holding weighting has a non-convex drawing | 171 | held (second half vacuous) |
| O6 | 4D orbits: failing patterns have multiplicity below 4 | 1,200 | held vacuously (no failures) |
| O7 | all four open shapes: P at every weighting within 20% of plain | 400 | held |

## The answer, in plain terms

The open shapes do not need the uniqueness argument at plain weights, because plain weights starve nothing. In every weighting
tried, the coordinate pattern lost to only one kind of rival: a bottleneck. Weaken the edges between large clusters of corners,
and those clusters moving against each other becomes the slowest vibration.

- Grand antiprism. One kind of edge joins its two rings of 50 corners. P fails exactly where 8 x (joining weight) drops below the
  smallest symmetric eigenvalue, at 180 of 1,711 points of the weight triangle (10.5%). The failing pattern is always one ring
  against the other (multiplicity 1, entirely on that pattern). With the ring edges at weight 1, the joining edges must drop below
  0.146 before P fails. Plain weights are 6.8 times above that, and at plain weights the ring pattern sits at 8, 4.5 times
  lambda_2.
- The 4D rotation-group orbits never failed in 1,200 weightings, even at weight ratios up to 1 : 170,000. The unregistered
  starvation look shows why. Cutting their network apart takes at least 3 of their 6 edge kinds, and P fails only when 4 kinds
  are starved about 100 times and the network splits into a few big clusters (2, 3, 4 or 6, or one particular 24). Splits into
  many small clusters keep P even at 1 : 1,000. Then the clusters themselves form a smaller symmetric network, and its slowest
  pattern is again the coordinate pattern: 95-100% of the slowest pattern is constant on the clusters.
- Convexity is not what decides. 12 weightings of the grand antiprism have a convex slowest symmetric drawing and still fail P,
  because the ring pattern undercuts it. In the Wythoff case the uniqueness count rules such undercutting out; for the open shapes
  only the margin does.
- Plain weights sit well inside. At plain weights the next pattern above lambda_2 is 1.99 times higher (grand antiprism), 2.10
  (A4+), 2.26 (B4+) and 2.56 (F4+).

## Read, not predicted

- The slowest symmetric drawing was a convex copy in all 771 convexity checks without mirrors: snub cube 200 of 200, grand
  antiprism 171 of 171, A4+ orbit 400 of 400. That includes the weightings where P fails. So convexity of the slowest symmetric
  drawing seems to hold whatever the weights, even without mirrors. For Wythoff shapes this is the Perron-Frobenius step; here I
  have no reason for it.
- The grand antiprism's convex redrawings: 90 of its 360 symmetric drawings are convex copies. Their Izmestiev weights run from
  near one corner of the weight triangle to near another (joining-edge share from 0.003 to 0.982), passing 0.10 from the plain
  point. P holds all along this curve (O3), and the failure band lies along the edge where the joining weight is small.
- Snub cube: all 200 weightings hold P with a convex drawing, so neither direction met a counterexample.
- Starvation (unregistered; data in open_checks.json). For every minimal set of edge kinds that cuts the network apart, I set
  those kinds to 0.1, 0.01 and 0.001 times the others:

  | Shape | Cut sets | P fails at 0.01 when | Failing pattern's multiplicity | Share constant on the clusters |
  |---|---|---|---|---|
  | grand antiprism | 1 (2 rings of 50) | always (already at 0.1) | 1 | 1.000 |
  | A4+ orbit | 5 | 6 clusters of 10 | 5 | 1.000 |
  | B4+ orbit | 6 | 12 clusters of 16; 4 of 48 | 6; 3 | 0.995; 1.000 |
  | F4+ orbit | 7 | 24 clusters of 24 (one of two such cuts); 3 of 192; 2 of 288 | 6; 2; 1 | 0.998; 1.000; 1.000 |

  Every other cut keeps P at all three levels.

## O6 held vacuously, and its idea was wrong

O6 predicted that a failing pattern would always be smaller than the coordinate pattern (multiplicity below 4). No registered
weighting failed, so the check passed without testing anything. The starvation look then forced failures with multiplicity 5 (A4+)
and 6 (B4+, F4+). The right description is not "smaller" but "constant on the clusters left by the starved edges". Its multiplicity
is whatever the cluster network's slowest pattern has.

## Fact and assumption

- Facts, computed here: every number above, on these four shapes and these weightings.
- Interpretation: "a bottleneck is the only rival" is a mechanism read off these cases, not a theorem. Nothing here proves that
  only cluster patterns can undercut the coordinate pattern. The reason plain weights work on the open shapes is therefore a
  measured margin, not a proof.
- The starvation look was designed after the registered results were in.

## Limits

1. Four open shapes, one generic orbit per 4D group. Each has the same network counts as beyond-report's three.
2. Weights were sampled (300 random and 100 near plain per orbit), not exhausted; only the grand antiprism's triangle was mapped
   fully.
3. Convexity was checked only for the snub cube, the grand antiprism (coarse grid) and the A4+ orbit.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/open_data.py   # about 1.5 minutes, one process
