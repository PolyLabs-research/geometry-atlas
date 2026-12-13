# Relations between the hub shapes: report

2026-12-13. Predictions: docs/shapes/relations-predictions.md (commit 6906a4a, before any code). No amendment.
Data: data/shapes/relations.json, relations_checks.json. Page: docs/shapes/shape-explorer.html.

## Result

5 of 7 held: D1, F1, C1, C4, C5. C2 and C3 FAILED and are kept.

- D1 held: for all 23 regular shapes the reversed symbol is in the catalogue, its faces by dimension are reversed, and ringing the other end node of the same group builds it.
- F1 held: stop 1's facet for each regular shape is the shape whose symbol drops the last entry.
- C1 held: 2 tetrahedra in the cube; 5 cubes and 10 tetrahedra in the dodecahedron; 3 squares in the octahedron; no 3D shape inside the tetrahedron, octahedron or icosahedron.
- C2 FAILED on one part: 5-cells in the 120-cell are 840, not the 120 I recalled (120 may be the size of one partition of its corners; not checked). The other parts held: 2, 3, 3, 25, 75, 75 as predicted, no 5-cell in the 600-cell, and the 120-cell holds 24-cells (225) and 600-cells (10).
- C3 FAILED: my 'no cube inside a higher cube' was too broad. I had derived it only for an (n-1)-cube in an n-cube. The search found 120 cubes in the 6-cube and 1,680 tesseracts in the 8-cube (repeat each coordinate: an m-cube sits in an mk-cube). The 7-orthoplexes in the 8-orthoplex were found but their count did not finish within the search budget, so that part does not hold either. Hadamard's rule held for every n from 3 to 8 (orthoplex in cube only for n = 4, 8; simplex in cube only for n = 3, 7), and the (n-1)-orthoplex counts held for n = 4 to 7.
- C4 held: E8's shape holds the 24-cell, 16-cell, tesseract, 8-orthoplex, triangle, square and 6-gon; no 600-cell, no simplex of 3 or more dimensions, no 5-, 6-, 7-cube.
- C5 held: no permutohedron's corners inside the next; they are its facets (stop 1).

## Not predicted, read from the data

- regular 3-gon in 6-gon (permutohedron of 3): 2
- regular 4-gon in octahedron: 3
- tetrahedron in cube: 2
- tetrahedron in dodecahedron: 10
- cube in dodecahedron: 5
- regular 4-gon in truncated octahedron (permutohedron of 4): 6
- regular 4-gon in 16-cell: 6
- octahedron in 16-cell: 4
- regular 4-gon in tesseract: 12
- octahedron in tesseract: 8
- 16-cell in tesseract: 2
- regular 3-gon in 24-cell: 32
- regular 4-gon in 24-cell: 18
- 6-gon (permutohedron of 3) in 24-cell: 16
- octahedron in 24-cell: 12
- 16-cell in 24-cell: 3
- tesseract in 24-cell: 3
- regular 3-gon in permutohedron of 5: 120
- regular 4-gon in permutohedron of 5: 90
- 6-gon (permutohedron of 3) in permutohedron of 5: 60
- regular 3-gon in 600-cell: 400
- regular 4-gon in 600-cell: 450
- regular 5-gon in 600-cell: 144
- 6-gon (permutohedron of 3) in 600-cell: 200
- octahedron in 600-cell: 300
- 16-cell in 600-cell: 75
- tesseract in 600-cell: 75
- 24-cell in 600-cell: 25
- regular 3-gon in 120-cell: 3,200
- regular 4-gon in 120-cell: 4,050
- regular 5-gon in 120-cell: 1,440
- 6-gon (permutohedron of 3) in 120-cell: 1,600
- octahedron in 120-cell: 2,700
- 5-cell in 120-cell: 840
- 16-cell in 120-cell: 675
- tesseract in 120-cell: 675
- 24-cell in 120-cell: 225
- 600-cell in 120-cell: 10
- regular 4-gon in 5-orthoplex: 10
- octahedron in 5-orthoplex: 10
- 16-cell in 5-orthoplex: 5
- regular 4-gon in 6-orthoplex: 15
- octahedron in 6-orthoplex: 20
- 16-cell in 6-orthoplex: 15
- 5-orthoplex in 6-orthoplex: 6
- regular 4-gon in 6-cube: 160
- tetrahedron in 6-cube: 240
- cube in 6-cube: 120
- regular 4-gon in 7-orthoplex: 21
- octahedron in 7-orthoplex: 35
- 16-cell in 7-orthoplex: 35
- 5-orthoplex in 7-orthoplex: 21
- 6-orthoplex in 7-orthoplex: 7
- 7-simplex in 7-cube: 480
- regular 4-gon in 8-orthoplex: 28
- octahedron in 8-orthoplex: 56
- 16-cell in 8-orthoplex: 70
- 5-orthoplex in 8-orthoplex: 56
- 6-orthoplex in 8-orthoplex: 28
- 7-orthoplex in 8-orthoplex: found; count not finished
- regular 3-gon in E8's 240-corner shape: 2,240
- regular 4-gon in E8's 240-corner shape: 3,780
- 6-gon (permutohedron of 3) in E8's 240-corner shape: 1,120
- octahedron in E8's 240-corner shape: 37,800
- 16-cell in E8's 240-corner shape: 122,850
- tesseract in E8's 240-corner shape: 9,450
- 24-cell in E8's 240-corner shape: 3,150
- 5-orthoplex in E8's 240-corner shape: found; count not finished
- 6-orthoplex in E8's 240-corner shape: found; count not finished
- 7-orthoplex in E8's 240-corner shape: found; count not finished
- 8-orthoplex in E8's 240-corner shape: found; count not finished
- regular 4-gon in 8-cube: 2,240
- octahedron in 8-cube: 13,440
- 16-cell in 8-cube: 30,240
- tesseract in 8-cube: 1,680
- 5-orthoplex in 8-cube: found; count not finished
- 6-orthoplex in 8-cube: found; count not finished
- 7-orthoplex in 8-cube: found; count not finished
- 8-orthoplex in 8-cube: found; count not finished

Counts that match figures I remember (not checked against a source here): 3,150 24-cells in E8's shape (the D4 subsystems of E8); 25 24-cells in the 600-cell.

## Searches that did not finish

- 9 found at least one copy but the count did not finish within 400,000 search steps: 7-orthoplex in 8-orthoplex; 5-orthoplex in E8's 240-corner shape; 6-orthoplex in E8's 240-corner shape; 7-orthoplex in E8's 240-corner shape; 8-orthoplex in E8's 240-corner shape; 5-orthoplex in 8-cube; 6-orthoplex in 8-cube; 7-orthoplex in 8-cube; 8-orthoplex in 8-cube.
- E8's 240-corner shape in 8-cube: UNDECIDED (budget ran out with none found). A counting argument of mine, not run: its corners' inner products (0, ±1/2, ±1 of the radius squared) force cube corners an even number of coordinates apart, at most 128 of the 256, fewer than 240. So it cannot fit; the search did not show that.

## Method and limits

1. Corners inside means same centre and same radius after scaling; a shape inside another at a different centre (for example a facet's own corners) is not counted here; facets are their own relation.
2. The search fixes one corner of the larger shape and uses that both shapes are vertex-transitive (true for every Wythoff orbit); copies = copies through that corner x corners of B / corners of A.
3. Facet types come from stop 1; three facets of the permutohedra have no name there (12, 36, 48 corners; by my reading a 6-gon prism, a 6-gon times 6-gon, a truncated-octahedron prism, not checked).
4. Single process, 75 seconds. Reproduce: `uv run python scripts/relations_data.py`.
