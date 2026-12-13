# Why simple shapes make the slowest spring vibration equal lambda_2: report

2026-12-13. Predictions: docs/symmetry/vibrations-predictions.md (commit bc87484, before any code). No amendment.
Data: data/symmetry/vibrations_shapes.parquet, vibrations_checks.json.

## Result

3 of 3 held. No check failed.

| | Check | Cases | Result |
|---|---|---|---|
| V1 | symmetric movement fields: dimension = number of rings; K = L x I on them; their eigenvalues are eigenvalues of L at least d times | 373 shapes | held |
| V2 | simple shapes: the slowest vibration sits exactly on the floor set by the corner, mu = 2 gamma_min | 83 simple shapes (6 simplices) | held |
| V3 | simple non-simplex shapes: 2 gamma_min = the smallest symmetric eigenvalue = lambda_2; simplices: 2 gamma_min below it | 83 | held |

Controls: for all 117 non-simple shapes computed, the slowest vibration is above their floor (which is 0) and below the smallest
symmetric eigenvalue, so "the floor is reached" and "the symmetric mode is the slowest" both fail there, as they should.

## The explanation, in plain terms

1. Symmetric movements see the springs as plain links. If every corner moves by the mirror image of its neighbour's movement, the
   two ends of each edge move by mirror images, and their difference points along the edge. A spring then feels all of it, exactly
   as a plain link in the corner network would. So the springs and the network give the same numbers on symmetric movements, for
   every shape (V1).
2. Simple shapes have a floor. At a corner of a simple shape the d edges point in d independent directions, so no pattern of
   tensions cancels there; the least net force per unit of tension is fixed by the angles between the edges at one corner
   (2 gamma_min). Every vibration is at least that slow-limit, and one reaches it exactly (V2).
3. For simple shapes other than simplices, the tension pattern that reaches the floor is the symmetric one, the same tension on
   every edge of a kind; by 1 its number is the network's, and it is lambda_2 (V3). For simplices every pair of edges at a corner
   meets at 60 degrees, so pulling evenly is the strongest pattern, not the weakest; the floor (1) is reached by lopsided tensions
   summing to zero at each corner, below lambda_2.
4. Shapes that are not simple have more edges than dimensions at a corner, so tensions can balance there: no floor, and the slowest
   vibration falls below lambda_2 in every case computed.

## Read, not predicted, and still open

For all 373 shapes (simple or not), lambda_2 equals the smallest eigenvalue on symmetric movement fields: lambda_2's patterns always
include the symmetric ones (the "standard" pattern, the way the coordinates transform). This is the piece that turns the floor into
lambda_2, and I do not have a reason for it; from memory it is related to results on spectral polytopes (a polytope drawn by its own
graph's eigenvectors), not checked here.

## Limits

1. Shapes with stored coordinates in dimensions 3 to 8; mechanics from spectral_shapes (dense up to dimension x corners = 3,000) and,
   for 31 larger simple shapes, the sparse computation of amendment A2.
2. The three pieces are my derivations; the checks confirm them on this catalogue, they are not proofs. The floor being reached
   (V2) is shown by computation, not argued in general.

## Reproduce

    uv run python scripts/vibrations_data.py   # about 2.5 minutes, one process
