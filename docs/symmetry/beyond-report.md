# Does the slowest vibration always carry the shape's own pattern? Outside the catalogue: report

2026-12-13. Predictions: docs/symmetry/beyond-predictions.md (commit 4ced663, before any code). No amendment.
Data: data/symmetry/beyond_catalogue.parquet, beyond_shapes.parquet, beyond_checks.json. Script: scripts/beyond_data.py.

## Result

17 of 18 checks held. The one failure is a control (C3): its design does not fit 7 of its 16 shapes (see below). Kept as a failure.

| | Check | Cases | Result |
|---|---|---|---|
| B1 | catalogue, 2+ rings: the slowest symmetric field's ring weights are all positive | 301 | held |
| B2 | catalogue: exactly one symmetric network matrix kills that drawing (u = 1) | 373 | held |
| B3 | Izmestiev's matrix: balance, one positive eigenvalue, corank d (3D, 4D; shape and drawing) | 56 x 2 | held |
| B4a | Izmestiev's matrix of the drawing = lambda_2 I - L, up to scale | 56 | held (worst 6.5e-14) |
| B4b | the uniform shape's own matrix is proportional to lambda_2 I - L exactly when the one-orbit rule holds | 56 | held |
| B5 | no mirrors needed, u = 1: same network, P, multiplicity d, Izmestiev proportional | 43 | held |
| B6 | no mirrors needed, u >= 2: P holds | 13 | held |
| B7 | products: P, lambda_2 and multiplicity as predicted, drawing flat; Izmestiev ratios at three heights | 92 + 126 | held |
| B8 | Catalan solids: P, one-sign scalars, proportional where u = 1, two exact values | 13 | held |
| B9 | not convex: obtuse links fail, star polygons fail, 11 exact values | 66 | held |
| B10a-d | two parts: convex always 2; 2 wherever P holds; obtuse links give more; 600-cell 72 degrees has 2 yet fails | 534, 22, 32, 1 | held |
| C1 | group orders found from the corners = known orders; groups closed | 243 | held |
| C2 | hull edges: Catalans match face boundaries; snub 24-cell 432, grand antiprism 500 | 161 | held |
| C3 | twisted fields on the 16 3D shapes: smallest eigenvalue strictly above lambda_2 | 16 | FAILED (7) |
| C4 | general code on the 16 3D shapes: one symmetric eigenvalue = lambda_2, multiplicity 3 | 16 | held |

## The open piece, closed for the catalogue

The question from vibrations-report: why is lambda_2, the slowest vibration of the corner network, always a symmetric pattern?
The answer has three steps. Each one was checked on every catalogue shape.

1. The slowest symmetric vibration draws a convex copy of the shape (B1, 301 of 301). On symmetric movements, the network acts
   through a small k x k matrix built from the mirrors (k = rings). Its off-diagonal entries are never positive, so by
   Perron-Frobenius its slowest pattern has every ring weight positive. That pattern is the same Wythoff shape with other edge
   lengths, the same rings and the same network. In 3D the ratio of its two edge lengths has closed forms: truncated tetrahedron 2,
   truncated octahedron and rhombicuboctahedron sqrt2, truncated cuboctahedron sqrt3, rhombicosidodecahedron phi, truncated
   icosidodecahedron 2cos18 degrees.
2. Only one symmetric network matrix kills that drawing (B2, 373 of 373). Symmetric matrices on the network have one number per
   kind of edge plus one for the diagonal. Asking them to kill the drawing leaves one solution, up to scale.
3. Izmestiev's theorem does the rest (B3, B4a). Every convex shape has a matrix of this form, built from its polar. It kills the
   coordinates, has exactly one positive eigenvalue and has corank d. For the drawing from step 1, that matrix and lambda_2 I - L
   must be the same one (step 2), and in the data they agree to 6.5e-14, with all edge weights equal. So lambda_2 I - L has one
   positive eigenvalue and corank d. Every other vibration is faster, and lambda_2 has multiplicity exactly d.

For the uniform shapes themselves, Izmestiev's matrix has unequal edge weights exactly when the one-orbit rule fails (B4b; 22
shapes proportional to 2.3e-15, the other 34 at least 0.017 away). That is the earlier finding (control = elasticity iff one
diagram orbit) seen from a new side.

The argument also works with any positive weights on the edge kinds. Correction after the literature check
(docs/symmetry/beyond-literature.md): for the all-rings shapes this was already known. Ivrissimtzis and Peyerimhoff (2013) have
step 1 and P, and Ivrissimtzis, Lange, Liu and Peyerimhoff (2024) settled their Remark 1.11(a) with Izmestiev's corank. An earlier
version of this paragraph said our argument "settles" that remark; that was wrong. What the argument adds is every other ring
pattern. That answers Winter's Question 3.20 for all Wythoffian polytopes of irreducible groups, and four of our drawings answer
his Question 3.19 in the negative (see the literature note).

## Outside the catalogue: what each ingredient does

- Mirrors are not needed (B5, B6). The snub cube, snub dodecahedron, snub 24-cell, grand antiprism, and 52 random orbits under
  rotation groups (T, O, I, T_h, and A4+, B4+, D4+, F4+ in 4D) all have lambda_2 symmetric, with multiplicity d. In every one, the
  slowest symmetric drawing is a convex copy with exactly the same network. Without mirrors there is no Perron-Frobenius argument,
  but step 1's conclusion still held each time. Where u = 1 (43 shapes), Izmestiev's matrix of the drawing equals lambda_2 I - L
  (2.5e-14).
- Splitting the symmetry breaks the full pattern but not P (B7). In prisms, antiprisms, duoprisms and prisms over the 3D shapes,
  lambda_2 holds only one piece of the coordinate space. The slowest drawing is flat (84 of 85 non-square products; the
  cuboctahedral prism is a tie, multiplicity 4). Izmestiev shows why:
  - The weights must give both pieces the same eigenvalue, so their ratio is fixed whatever the height: 1/(1 - cos(2pi/p)) for
    prisms and (1 + cos(pi/p))/(1 - cos(2pi/p)) for antiprisms (phi^2 for the pentagonal one). Checked at three heights for all 42
    to 3.6e-15.
  - Plain weights (ratio 1) are reachable only for the cube and the octahedron.
  - The square duoprisms (p = q) have one kind of edge and behave like the catalogue.
- Corners not all alike (B8). All 13 Catalan solids have lambda_2 symmetric, with multiplicity 3. The exact values matched:
  rhombic dodecahedron (7 - sqrt17)/2 and triakis tetrahedron 5 - sqrt5. The slowest drawing does not keep their network (it folds
  the faces), except in the pentakis dodecahedron. But each corner kind is only rescaled, and always by a positive factor. Where u
  = 1 (rhombic dodecahedron and triacontahedron), Izmestiev's matrix rescaled by those factors equals lambda_2 I - L (8.7e-16).
- Convexity is what matters (B9, B10).
  - Linking the corners of a regular shape at an obtuse distance always fails: the coordinate pattern's eigenvalue lies below the
    average of the others, so it cannot be the top one. This covers the Kepler-Poinsot networks, the obtuse star polygons, and
    three 600-cell classes.
  - Every exact value predicted from the 600-cell's characters and the dodecahedron's recurrences came out as computed. Examples:
    the 72-degree class has lambda_2 = 12 - 4phi with multiplicity 9; the 120-degree class has 15 with multiplicity 32.
  - Some acute links fail too: the 600-cell at 72 and 90 degrees, eight acute classes of the 120-cell, and the acute stars {9/2}
    and {11/2}.
  - On every convex shape, and wherever P holds, each direction cuts the corners into exactly 2 connected parts. Obtuse links
    always cut into more (a star polygon {p/q} into exactly 2q; the great stellated dodecahedron's network into up to 14). But the
    600-cell's 72-degree class and the 120-cell's failing acute classes keep 2 parts while failing. Two parts are needed, not
    enough.

## Read, not predicted

- The slowest vibration can be more symmetric than the shape. It sees the network's symmetry, not the shape's:

  | Shape (symmetries) | Network | Slowest drawing (symmetries) |
  |---|---|---|
  | random T-orbit (12) | icosahedron's | regular icosahedron (120) |
  | random T_h-orbit (24) | rhombicuboctahedron's | drawing with 48 |
  | random D4+-orbit (96) | snub 24-cell's | snub 24-cell (576; edges not all equal) |
  | random A4+-orbit (60) | | drawing with 120 |
  | random F4+-orbit (576) | | drawing with 1152 |

- Still open: 10 shapes where the argument does not reach (u >= 2 even under the drawing's own symmetry). These are the grand
  antiprism (u = 2) and the A4+, B4+ and F4+ orbits (u = 3). There, P holds and the drawing is a convex copy, but Izmestiev's matrix
  of the drawing differs from lambda_2 I - L (by 0.07 to 0.12). The same goes for 9 Catalan solids with u >= 2. A quick
  exploration (not registered) sampled positive weightings among the symmetric matrices that kill the drawing:
  - grand antiprism: 7 of 35 samples have the wrong eigenvalue pattern;
  - A4+ orbit: 1 of 19;
  - B4+ and F4+ orbits: 0 of 16 and 0 of 14.

  The wrong ones have lopsided weights (for example 1 : 0.095 : 0.095). So "convex drawing plus positive weights" is not enough.
  The plain network lands in the right region every time, and I do not have the reason.
- My expected sorting by u was wrong for two families; the code decided, as registered. The random T_h orbits have 48 edges (4 at
  a corner), not the 60 I reckoned, and u = 1. The snub 24-cell also has u = 1.
- The 120-cell, corners linked one distance class at a time: 29 connected classes. P holds for 7 (all acute), and fails for 8 acute
  and 14 obtuse ones.

## C3 failed (kept)

The control asked that the "twisted" symmetric pattern (each corner's movement times the sign of the symmetry) sit strictly above
lambda_2. For 7 of the 16 shapes (tetrahedron, octahedron, cube, cuboctahedron, icosahedron, dodecahedron, icosidodecahedron) no
twisted pattern exists: each corner is fixed by two or more mirrors, which force a twisted movement to zero. So there was no
eigenvalue to compare. For the 9 shapes where twisted patterns exist, all 9 sit strictly above lambda_2 (for example 5 against 1 for
the truncated tetrahedron). The check was badly chosen for edge-transitive shapes. Families B, D and B4b already show that the main
checks can fail.

## Fact and assumption

- Facts, computed here:
  - every number above;
  - groups found from the corners alone (orders as known, closed);
  - hull edges exact (linear programs: every edge has slack at least 0.0028, every non-edge at most 0).
- Imported: Izmestiev's theorem (Theorems 2.4 and A.10, read in the paper). The properties used were rechecked on our 112
  matrices.
- My derivation: the three steps above. The numbers check every step on the catalogue, but this is not a written proof checked by
  anyone else. "Settles Remark 1.11(a)" rests on it.
- Not searched: whether the argument is already in the literature beyond the two papers read (Winter's thesis is a likely place).

## Limits

1. Catalogue: shapes with stored coordinates, dimensions 3 to 8 (B1, B2); Izmestiev's matrix only in 3D and 4D.
2. Outside it: a sample, not a census. There are 10 random orbits per 3D group and 3 per 4D group. There are no non-convex shapes
   besides the distance classes, and no shapes in 5D or more.
3. u is a numerical rank (smallest nonzero singular value at least 0.014 of the largest, everywhere).

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/beyond_data.py   # about 1 minute, one process
