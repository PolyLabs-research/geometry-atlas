# geometry-atlas

Datasets for the fields of mathematics, grounded in geometry. Each stop writes its predictions first,
builds its tables, checks them a second way, and is judged against the predictions.

## The structures, in pictures

**The objects.** A polytope's corners and edges.
- Top: the truncated icosahedron and its slowest vibration, which draws the same shape again (Theorem A below).
- Bottom: the icosahedron and its −√5 Galois twin, the great icosahedron.

Both pairs come from the explorers [slowest-drawing.html](docs/symmetry/slowest-drawing.html) and
[galois-twins.html](docs/symmetry/galois-twins.html).

<img alt="The truncated icosahedron beside its slowest drawing, and the icosahedron beside its Galois twin, the great icosahedron" src="docs/figures/objects.png" width="100%">

**The lattice.** The rings of functions on the corners lead to Shoji's modules.
- For one Jordan type ν they form a lattice.
- An orbit chooses, for each column of ν, whether it is B-type (factor Δ_B, blue) or D-type (factor Δ_D, orange).
- Going up the lattice the modules shrink, and they do so by quotients (the order law, proved).
- The numbers are the modules' dimensions.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/lattice-dark.svg">
  <img alt="The lattice of Shoji's modules for nu = (4,2) and nu = (3,2,1), each orbit drawn as the columns of nu coloured by type, with the module dimensions" src="docs/figures/lattice-light.svg" width="100%">
</picture>

**Copies and levels.** This is how the modules divide a representation that occurs twice. For ν = (3,1,1), every copy has its own
level, and each module holds exactly the copies at or above it. This is proved for every (a,1,1) (stage 16).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/levels-dark.svg">
  <img alt="For nu = (3,1,1), the number of copies of three representations held by each module of the lattice" src="docs/figures/levels-light.svg" width="100%">
</picture>

**The frontier.** The exact count, copies = min(multiplicity, routes), holds for two rows and for (a,1,1), and fails beyond them. The
route count stays an upper bound throughout (stages 17 and 18). Stage 19 closes the gap: every copy is a pair of tableaux whose
letters give its level, and that rule reproduces every count with n <= 11 (stages 19 and 20). It is proved for every orbit
of every hook (stages 20 and 22).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/frontier-dark.svg">
  <img alt="Share of cases where copies equal min(m, routes): 100% for two rows and (a,1,1), 79 to 88% beyond" src="docs/figures/frontier-light.svg" width="100%">
</picture>

[scripts/readme_figures.py](scripts/readme_figures.py) redraws the last three from data/symmetry, in light and dark versions. The first is
cropped from screenshots of the two explorers.

## Results so far

A plain-language account, with every study's outcome, is on the website:
[polylabs-research.net/geometry-atlas](https://polylabs-research.net/geometry-atlas). To cite, see
[CITATION.cff](CITATION.cff).

- **Theorem A** (the note, [docs/symmetry/note/wythoff-theta2.pdf](docs/symmetry/note/wythoff-theta2.pdf), a preprint
  released as [note-v1.0](https://github.com/PolyLabs-research/geometry-atlas/releases/tag/note-v1.0)). For every
  Wythoffian polytope of a finite irreducible reflection group of rank d, and any positive weights on its edge orbits, the
  second-smallest eigenvalue λ₂ of the weighted Laplacian of the edge graph has multiplicity exactly d. Its eigenspace is
  spanned by the coordinates of a second Wythoffian polytope with the same ringed set, so every such polytope is
  combinatorially equivalent to a θ₂-spectral one. This answers Winter's Question 3.20 (2021 thesis) for these polytopes.
  Exact certificates for the snubs extend it to every irreducible convex uniform polytope of dimension at most 4
  (Theorem D). Four certified examples, the grand antiprism among them, answer his Question 3.19 in the negative
  (Proposition C).
- **The exponent law, proved** ([docs/symmetry/exponent-law.md](docs/symmetry/exponent-law.md)). In all 373 catalogue
  shapes the λ₂ eigenspace, written as polynomials in the corner coordinates, has degree exactly the r′-th exponent whose
  invariant the ring symmetries fix, with its energy in exactly those degree layers. The proof is on paper from Theorem A,
  Solomon's theorem, averaging and Schur orthogonality. General position comes from Vandermonde lemmas in Lean (types A,
  B, D, every corner) and from exact certificates over Q, Q(√2) and Q(√5) (E6 to E8, F4, H3, H4).
  Without the corner limit (all 482 exceptional ring sets, and A, B, D to rank 9; exponent-law-all-report.md) it holds at
  equal ring values and unit weights in E6, F4, H3, H4 and all but three E7/E8 ring sets. On E7's 3A1 face the gradients
  follow F4's degrees (2, 6, 8, 12), so the right exponents are the jump points of the gradient flag. 14 multi-orbit shapes,
  among them an E8 polytope with 181,440 corners, turn out to be θ₂-spectral themselves (S·(2m) ∝ 1).
- **The ladder above λ₂** (stages 1 to 7, docs/symmetry/ladder-report.md to ladder7-report.md).
  - In type A the graded functions on the corners are the cohomology of a Springer fibre (Garsia–Procesi). This predicts
    every representation in every degree, in all 155 shapes.
  - Beyond type A, by Carrell's theorem, each mismatch proves that H\*(B) → H\*(B_u) is not onto. Such classes were
    found in E6, E7, E8 and type D.
  - Unexpected purity is mostly a coincidence of the uniform shape.
  - Type B (exotic-report.md): every type-B shape's graded corners are the cohomology of one of Kato's exotic Springer
    fibres (Shoji's Kostka functions for double partitions): full characters for all 87 shapes with n <= 6, Hilbert series for
    all 127 with n <= 8, where ordinary SO/Sp fibres fail in 70. The orbit is ((z) u {min(nu_i, z)}, {nu_i - z > 0}) from the
    block sizes nu and the zero block z; the n-cube is (empty, (n)).
    Proved for every n when no coordinate is zero: the ring is H~_nu[X + qY; q^2] (squarefree signs times Garsia-Procesi in
    the squares), and that is the exotic row (empty; nu) by Liu-Shoji's Lemma 3.4, which rests on Achar-Henderson's
    Proposition 5.8 (exotic-proof-report.md, exotic-proof-2-report.md; checked exactly to n = 10). With a zero coordinate:
    computed exactly for all 56 shapes with n <= 6; one formula covers every shape, with Achar-Henderson's generalised Hall
    polynomials in place of ordinary ones. Part 3 (exotic-proof-3-report.md): the corners' ring is Shoji's module
    C[x]/Ann(V^xi) for every shape and every n (a root-product polynomial f_xi generates all the harmonics; given Kato's
    theorem when there is a zero block), so the type-B statement is a theorem; the block rule has two explanations.
    Written up as a second note, a draft: [docs/symmetry/note/typeb-shoji.pdf](docs/symmetry/note/typeb-shoji.pdf)
    (references audited in typeb-references-audit.md).
  - Type D (typeD-report.md to typeD-23-report.md). A half orbit has no zero coordinate and a fixed product of signs; its ring
    splits over complementary sign patterns.
    - For odd n the ring is a W(B_n)-module generated by its top degree (87 of 87 ring sets, n <= 11). The top is the sum of
      chi^xi' over the xi' = (lambda'; mu') with lambda' + mu' = nu and |mu'| as large as possible but at most floor(n/2).
    - With one such xi' the ring is Shoji's module R^xi'.
    - With ties its character is the inclusion-exclusion of the exotic rows over joins (the larger lambda' part by part). This
      was read off stage 4, then registered and held on 32 new ring sets at n = 9 and 11, including four-way ties.
    - As subspaces, the harmonics of two tied Shoji modules meet exactly in their join's (42 of 42 pairs).
    - Underneath is a lattice law for Shoji's modules of one Jordan type, with no half orbit in it (stage 6, typeD-6-report.md).
      It held on all 81 nu with n <= 11 and |Y| <= 840 (849 orbits):
      - inclusion of the harmonics follows lambda' part by part;
      - intersections are joins;
      - sums obey inclusion-exclusion.
      For nu = (n), the squarefree monomials are one basis adapted to all of them.
    - The order part of that law is proved for every n, in both directions (stages 7 and 9): H^eta is inside H^xi exactly when
      xi <= eta, so R^eta is a quotient of R^xi exactly then.
      - "If" is an explicit derivative identity along the covers of Xi(nu).
      - "Only if" reads the Specht modules at the top y-degree.
      - So the whole law holds whenever Xi(nu) is a chain: nu with at most two part sizes, differing by one.
    - The graded pieces of the lattice (stage 8) have exactly the exotic rows' characters (checked without Kato), and are
      sign-twists of each other under (lambda'; mu') -> (mu'; lambda'). For two-row nu that twist is PROVED for every n (stage 13).
    - For two-row nu = (a, b) the whole law is PROVED for every n (stages 10 to 12).
      - The bottom is graded multiplicity-free.
      - A label chi^(alpha;beta) at y-degree e lies in H^xi exactly when mu'2 >= beta2, lambda'2 <= alpha2 + t and
        mu'1 >= beta1 - t, with t = b - e.
      - The proof uses column-derivative products with Pieri bounds for "only if", and an explicit Specht-product construction
        for "if". The formula was found from data (3,563 of 3,563 labels to n = 12) before the proof.
      - Stage 13: every label's level in closed form, (min(alpha1, a - beta2) - u, min(alpha1, b - beta2) - u) with
        u = e - alpha2 - beta2. The swap twist of the graded pieces is one explicit involution on labels. For odd n, the sum of
        H^xi over M(nu) has exactly the half orbit's dimension, 2^(n-1) C(n, b).
    - Beyond two rows (stage 14) the bottom repeats labels, exactly when nu has three or more rows (n = 4 to 10). The modules
      still cut each repeated label so that every copy has a level. Computed without Kato for all 45 nu of stage 8 (n <= 8), this
      gives the whole lattice law there, every antichain included. The law is equivalent to one inequality: the graded pieces'
      dimensions sum to at most |X|. Its necessary conditions, and the swap twist, hold for every nu with n <= 10.
    - The family nu = (a, 1, 1) (stage 15): a route rule says exactly how many copies of each label every module holds,
      [H^xi : chi] = min(m, R). R counts the ways a harmonic type of the triple column (B3 or D3) fits chi by horizontal strips with
      enough free sign coordinates. Found on a <= 4, it held out of sample on 11,100 of 11,100 cases (n <= 12, from the closures,
      Kato-free), with the lattice law. PROVED for every a (stage 16), with the whole lattice law for (a, 1, 1) as a corollary:
      the first family beyond two rows. A model in each y-degree reduces every module to spans of one small polynomial per triple.
    - The frontier (stage 17): the route count generalises to every nu (plethysm of the columns' harmonics) and is an upper bound
      for every nu with n <= 10 (1,072,340 of 1,072,340), but min(m, R) FAILS beyond two rows and (a, 1, 1): 82.9% agreement,
      first at (2,2,1) and (2,1,1,1) (n = 5, confirmed from the closures). Translates of the local harmonics satisfy extra relations.
    - Stage 18: stage 16's fixed-degree model holds for every nu tested (7,163 of 7,163, n <= 7). The losses are Garnir-type
      relations among placed products: 250 of 783 are kills inside one block, 533 are overlaps between blocks.
    - Stage 19: one level for every copy. Every copy of a label is a bitableau of content nu (Liu-Shoji). For each block, reflect
      its letters to the front of the alphabet (Lascoux-Schuetzenberger) and count them in the outside tableau; a copy survives an
      orbit when every part of the orbit's vector finds enough. Found on n <= 7, it held out of sample on every orbit with n = 8 to
      10 (694,421 of 694,421 entries, 966 orbits), so it accounts for all of stage 17's remainder. It is a conjectured charge
      formula for every double Kostka polynomial, checked for n <= 10.
    - Stage 20: the first block, proved where it can be. Without degrees the rule is a theorem for every orbit whose vector lies
      in one Jordan block (Achar-Henderson's subspaces and a torus). At the top orbit the module is the bottom of nu with its first
      row removed, the row put back by Jing's vertex operator, so the rule there is an identity of type A (checked for n <= 12,
      out of sample at n = 11 and 12). For hooks the whole first block is proved in every degree, with a shuffle lemma and the
      Hall-Littlewood Pieri rule; this includes the smallest failure of the routes, the top of (2,1,1,1). On a complete n = 11
      table the whole rule held on all 752 orbits, out of sample.
    - Stage 21: the swap twist is the exchange of the two tableaux. T* = (T''; T') has level nu - L(T) and degree
      deg T + 2|L(T)| - n, for every copy with n <= 11 (15,972,594 copies); so the size of a copy's level is a change of charge
      when its outside word is moved behind its sign word.
    - Stage 22: the remainder for hooks. The conjecture is proved at every orbit of every hook (m, 1^r), in every degree,
      including the orbits that need a reflection (the vector e_2) or a join (x^d e_1 + e_2); the exchange of stage 21 is
      proved for hooks too. So all 47,710 hook failures of the route count are explained by theorem; 131,638 remain, at shapes
      with two or more long columns.
    - Stage 23: the top orbit of every shape, and the first block of two long columns. Identity (E) is proved for every nu: the
      copies with every 1 outside are counted by Jing's operator on the bottom of nu-hat, a two-alphabet Jing theorem. The proof
      rests on an identity in the plactic monoid with no charge in it (the zeros' identity: pairs L, R with L.0^m.R = P carry
      Bernstein terms adding up to s_{sh P}), and it reproves Jing's theorem. Splitting the first block by dim(W cap C), the low
      strata are h_k times smaller tops, so the first block is proved in every degree for every nu with nu_2 <= 2 (hooks and two
      long columns), and at d = 0 and d >= nu_2 - 1 for every nu. 102,955 of the 179,348 route-count failures are now explained
      by theorem; 76,393 remain: 71,966 at later blocks and joins, and 4,427 at first-block orbits 1 <= d <= nu_2 - 2 of shapes
      with three or more long columns.
    - Written up as a third note, a draft:
      [docs/symmetry/note/lattice-shoji.pdf](docs/symmetry/note/lattice-shoji.pdf). It has the order law for every nu, the
      two-row lattice and its duality, the computations beyond two rows, and the half orbits that led there.
    - An explainer page puts all of this in the corners' terms:
      [docs/symmetry/shoji-modules.html](docs/symmetry/shoji-modules.html), which also opens on the
      [website](https://polylabs-research.net/assets/geometry-atlas/shoji-modules.html).
    - For even n the same rule gives the top degree and top dimension (40 of 40), but below the top the ring is not always a
      restricted Shoji module.
  - Polynomial degree orders the rungs best (median Kendall τ 0.977). Stage 7 says why: on every uniform polytope the
    degree-k harmonics vibrate on average at exactly δ(1 − P_k(α)), the sphere's Funk–Hecke multiplier at the edge angle. The
    vertex figure's distance from a spherical design sets the spread (zero up to its design strength: exact rungs). Inversions
    occur only between overlapping degree bands (0 of 4,747 separated pairs inverted).
- **Galois twins** ([docs/symmetry/galois-report.md](docs/symmetry/galois-report.md); the page
  [docs/symmetry/galois-twins.html](docs/symmetry/galois-twins.html) also opens on the
  [website](https://polylabs-research.net/assets/geometry-atlas/galois-twins.html)).
  Every conjugate of θ₂ draws the same graph again, and only θ₂'s drawing is convex. The icosahedron's −√5 twin is the
  great icosahedron.
- **Lean** ([lean/](lean/)). 26 theorems, with no sorry and only the three standard axioms, accepted by Lean's kernel and
  by nanoda (`lean/check.sh`).
- **The atlas** ([docs/route.md](docs/route.md) and the stop reports below). 61 stops through the 63 MSC2020 areas,
  walked from 10 to 12 December 2026. In stops 1 to 58, 382 of 407 predictions held and 25 failed, all kept
  (data/collection/ledger.parquet), and all 58 judges were re-run byte for byte.

## The route, the stops and the studies

- docs/route.md: a route through the 63 MSC2020 areas, built from the classification's own cross-references.
- Stop 1 (group theory, entered through reflection groups): docs/stop-01-report.md, data/coxeter/.
- Stop 2 (Lie groups, entered through root systems): docs/stop-02-report.md, data/lie/.
- Stop 3 (harmonic analysis on groups): docs/stop-03-report.md, data/harmonic/.
- Stop 4 (series and summability, kept small): docs/stop-04-report.md, data/summability/.
- Stop 5 (combinatorics: designs, mirror matroids, face counts): docs/stop-05-report.md, data/combinatorics/.
- Stop 6 (special functions, kept small): docs/stop-06-report.md, data/special/.
- Stop 7 (number theory: lattices, finite fields, partitions, primes): docs/stop-07-report.md, data/numbers/.
- Stop 8 (linear algebra, kept small): docs/stop-08-report.md, data/linear/.
- Stop 9 (K-theory: Witt groups, representation rings, Bott periodicity, class groups): docs/stop-09-report.md, data/ktheory/.
- Stop 10 (algebraic topology: quotients of the 3-sphere from the 600-cell, projective spaces, Betti numbers of Lie groups, flag manifolds, Grassmannians): docs/stop-10-report.md, data/topology/.
- Stop 11 (category theory and homological algebra: the orbit category of the 600-cell's group, a functor to chain complexes, mapping cones, a natural transformation, group homology from two resolutions, the atlas's own joins): docs/stop-11-report.md, data/category/.
- Stop 12 (manifolds: a census of the 600-cell's free quotients, fundamental groups from cells, linking numbers, surfaces, products of spheres): docs/stop-12-report.md, data/manifolds/.
- Stop 13 (algebraic geometry: curves over finite fields, singularities and McKay graphs, the 27 lines, blow-up lattices, reflexive polygons): docs/stop-13-report.md, data/algebraic/.
- Stop 14 (commutative algebra: invariant rings, face rings and the Lefschetz property, functions on orbits, Groebner bases, Betti numbers by Hochster's formula): docs/stop-14-report.md, data/rings/.
- Stop 15 (associative rings and algebras: group algebras and their blocks, icosians and Hurwitz's quaternions, Clifford algebras, Hecke algebras and Kazhdan-Lusztig polynomials, quaternion algebras over Q): docs/stop-15-report.md, data/noncommutative/.
- Stop 16 (nonassociative algebras: all 31 simple Lie algebras as multiplication tables, octonions and their integral forms, Jordan algebras, G2, F4 and E6 from derivations): docs/stop-16-report.md, data/nonassociative/.
- Stop 17 (field theory and polynomials: Galois groups from factor degrees modulo primes, period and cyclotomic polynomials, subfields of finite fields, constructible polygons, solvability): docs/stop-17-report.md, data/fields/.
- Stop 18 (several complex variables: Milnor and Tjurina numbers, Bergman kernels of the ball, bidisc and an egg, theta series and the j-function, Hodge numbers from Jacobian rings, domains of convergence): docs/stop-18-report.md, data/analytic/.
- Stop 19 (functions of a complex variable: conformal maps onto regular polygons, zeros of polynomials and Mahler measures, the zeta function and its 649 zeros up to height 1,000, the explicit formula against the table of primes, Riemann surfaces of 14 algebraic functions): docs/stop-19-report.md, data/complex/.
- Stop 20 (global analysis: Laplace operators and harmonic chains on 60 complexes, spectra of regular polytope graphs and of the 42 quotients of the 3-sphere, Morse counts on simple polytopes and geodesics on spheres, Lefschetz numbers, perturbed singularities, angle defects): docs/stop-20-report.md, data/globalanalysis/.
- Stop 21 (differential geometry: curvature of the 31 compact simple groups and of 24 symmetric spaces from brackets, second Einstein metrics, Gauss-Bonnet and parallel transport round triangles, the Hopf map on the 600-cell, torus knots, the moment map, shortest closed geodesics of the 42 quotients): docs/stop-21-report.md, data/diffgeo/.
- Stop 22 (quantum theory: spin and su(3), hidden symmetries of the hydrogen atom and the oscillator, Bell inequalities and the magic square, the finite geometry of Pauli operators, stabiliser codes on the Fano plane, qubit states as designs): docs/stop-22-report.md, data/quantum/.
- Stop 23 (relativity and gravitation: the Lorentz group and the sky, orbits and light round a black hole, curvature of exact solutions from their metrics, Regge's deficit angles on the four-dimensional shapes, Kerr black holes): docs/stop-23-report.md, data/relativity/.
- Stop 24 (operator theory: minimal polynomials and spectral projections of the regular shapes' graphs, heat flow and product formulas, the Volterra and Green's operators, Toeplitz matrices and the winding number, Szego's limit and Gessel's counts, the numerical range, Jacobi matrices, the transfer operator of the Gauss map): docs/stop-24-report.md, data/operators/.
- Stop 25 (integral equations: Fredholm's determinant and alternative on the string, Nystrom's method and Love's equation, Abel's equation and the curve of equal descent times, layer potentials on an ellipse and on spheres, the capacity of the regular polygons and of the five regular solids, equations on a half-line and Chandrasekhar's H-function): docs/stop-25-report.md, data/integraleq/.
- Stop 26 (ordinary differential equations: Sturm-Liouville problems, the hypergeometric equation round its singular points and Schwarz's polyhedral groups, Mathieu's band edges, Picard's iteration and blow-up, van der Pol's limit cycle, a boundary layer, curves from curvature): docs/stop-26-report.md, data/ode/.
- Stop 27 (dynamical systems: rotations, three gaps and continued fractions, the logistic map and Feigenbaum's constants, shifts and the cat map, billiards in the regular polygons, an ellipse and a stadium, the Lorenz equations and their Lyapunov exponents): docs/stop-27-report.md, data/dynamics/.
- Stop 28 (mechanics of particles and systems: Kepler's problem and its hidden symmetry, moments of inertia of the regular solids, frameworks of masses and springs on the 23 regular polytopes, Lagrange's points and the figure-eight, leapfrog and adiabatic invariants, Foucault's pendulum): docs/stop-28-report.md, data/mechanics/.
- Stop 29 (functional analysis: the regular polytopes as unit balls and their polars, volume products and John's ratios, Khinchin's inequality and slices of the cube, best constants on an interval, tight frames and equiangular lines, Hilbert's determinants and Muntz's distances, Lebesgue constants and Runge's example): docs/stop-29-report.md, data/functional/.
- Stop 30 (measure and integration: Cantor's sets and the devil's staircase, flakes of the regular polygons and solids and their dimensions, iterated integrals that disagree, concentration on spheres and cubes, Haar measure and the rotation groups of the solids): docs/stop-30-report.md, data/measure/.
- Stop 31 (real functions: Takagi's and Weierstrass's functions without a derivative, bounded and unbounded variation, Minkowski's question-mark function, convex duality on the regular polytopes, the classical inequalities, isoperimetric quotients and Minkowski sums of the solids, Gauss's arithmetic-geometric mean, Thomae's function): docs/stop-31-report.md, data/realfun/.
- Stop 32 (general topology: every topology on up to 6 points, Kuratowski's 14 sets, the polygons, solids and 4-polytopes as finite spaces, Cantor's set and Hilbert's curve, surfaces from gluing polygons, Hausdorff's distance, 18 classical spaces against pi-base): docs/stop-32-report.md, data/gentopology/.
- Stop 33 (difference and functional equations: walks on the solids and their recurrences, Conway and Coxeter's friezes on triangulated polygons, recurrences that repeat, the five-term relation of the dilogarithm, the pentagram map, Schroeder's and Abel's equations, the gamma function among its rivals, Cauchy's equation, Bernoulli's and Stirling's numbers): docs/stop-33-report.md, data/funceq/.
- Stop 34 (partial differential equations: drums with exact notes and what their notes tell, the lowest note and the torsion of the regular polygons against the disc, the Laplacian on the surfaces of the five solids, waves in two and three dimensions, Burgers's shock): docs/stop-34-report.md, data/pde/.
- Stop 35 (potential theory: the solids' graphs as resistor networks and random walks, Brownian motion leaving the regular polygons, the gravity of the five solids, charges on a sphere at their corners): docs/stop-35-report.md, data/potential/.
- Stop 36 (optics and electromagnetic theory: kaleidoscopes of the reflection groups, diffraction by polygonal openings, waveguides with polygonal cross-section, Fresnel's surface and thin films, polarisation and the geometric phase round the faces of the solids, rainbows and resonators): docs/stop-36-report.md, data/optics/.
- Stop 37 (fluid mechanics: flow in pipes of polygonal section, the added mass of a moving polygon, point vortices on a sphere at the solids' corners, water waves and Kelvin's wake, boundary layers, Karman's vortex street): docs/stop-37-report.md, data/fluids/.
- Stop 38 (geophysics: Maclaurin's spheroids and Jacobi's branch from direct potentials, the pull of a buried cube, geodesic grids from the icosahedron, four map projections, the shadow of a planet's core, equilibrium tides): docs/stop-38-report.md, data/geophysics/.
- Stop 39 (astronomy and astrophysics: Kepler's equation and Laplace's limit, stars as polytropes and Chandrasekhar's mass, Roche lobes and Hill's sphere, Kepler's nested solids against the planets, black-body light, the equation of time): docs/stop-39-report.md, data/astro/.
- Stop 40 (calculus of variations and optimal control: the brachistochrone and tautochrone, soap films between rings, the largest polygon of given perimeter, Steiner's shortest networks on the regular polygons and the cube, shortest paths on the solids' surfaces, bang-bang control and the quadratic regulator): docs/stop-40-report.md, data/variations/.
- Stop 41 (systems theory and control: consensus on the polytopes' graphs, steering a network from its corners, Routh and Kharitonov, the inverted pendulum, a Nyquist loop, Kalman's filter and Fibonacci's numbers): docs/stop-41-report.md, data/control/.
- Stop 42 (game theory, economics, finance: hide and seek on the polytopes' graphs, Morra, Nash equilibria and Wilson's oddness, Condorcet's paradox and its angle, power in the Security Council, the binomial tree and Black and Scholes, Kelly's bet): docs/stop-42-report.md, data/games/.
- Stop 43 (statistics: the polytopes' corners as spherical designs and their link to stop 35's gravity, Cramer and Rao, the bootstrap, dice shaped as the solids, the German tank problem, Marchenko and Pastur): docs/stop-43-report.md, data/statistics/.
- Stop 44 (probability theory: random walks on the polytopes' graphs, the ballot problem and Polya's walk, Buffon and Crofton on the polygons and the solids' mean widths, Berry and Esseen for dice, Polya's urn, spanning trees and connected frames): docs/stop-44-report.md, data/probability/.
- Stop 45 (statistical mechanics and the structure of matter: frustrated magnets on the solids and the dual's perfect matchings, the square-lattice Ising model by transfer matrices, Voronoi cells of stop 7's lattices as stop 1's polytopes, the 32 crystal classes, Einstein and Debye, square ice): docs/stop-45-report.md, data/matter/.
- Stop 46 (biology: virus capsids folded onto the icosahedron, Vogel's sunflower and Fibonacci, predators and prey, an epidemic, fixation of a gene, Murray's law for vessels, phylogenetic trees as stop 40's Steiner topologies): docs/stop-46-report.md, data/biology/.
- Stop 47 (classical thermodynamics and heat transfer: Carnot, Otto and Diesel engines integrated along their strokes, heat dying away on the solids' surfaces at stop 34's notes, Neumann's melting front, radiation view factors between the solids' faces, van der Waals's critical point and Maxwell's equal areas): docs/stop-47-report.md, data/thermo/.
- Stop 48 (mechanics of deformable solids: rigidity of bar frames on stop 1's edges (Cauchy, Dehn, Whiteley, Kalai's stresses), their spring vibrations, elastic constants of spring lattices on stop 7's lattices (isotropic exactly for the 4-design shells A2, D4, E6, E7, E8), Euler buckling and the elastica with stop 31's mean, Kirsch's hole; E6 failed, amendment held): docs/stop-48-report.md, data/elasticity/.
- Stop 49 (operations research: Klee-Minty cubes by an exact simplex method, diameters of stop 1's shapes under the Hirsch bound, the assignment problem and Birkhoff's polytope, maximum flows, shortest tours of the corners, vertex cover; O5 and its amendment failed on my cycle searches): docs/stop-49-report.md, data/oprog/.
- Stop 50 (computer science: a brute-force hull recovering stop 1's solids, random hulls (Renyi-Sulanke), sorting as walks on stop 1's permutohedra with stop 6's q-factorials and exhaustive worst cases, Gray codes and Hamiltonian cycle counts, graph automorphisms against stop 1's group orders, Batcher's networks on the cube's 0-1 corners, Dedekind numbers and Huang's sensitivity bound): docs/stop-50-report.md, data/compsci/.
- Stop 51 (information and communication: Hamming codes and stop 5's Fano plane, Golay codes and Steiner systems, E8 by Construction A = stop 7's lattice and stop 1's 240-corner shape, perfect-code parameters, channel capacities by Blahut-Arimoto, Lovasz theta and the pentagon's Shannon capacity; I6 failed on precision, amendment held): docs/stop-51-report.md, data/coding/.
- Stop 52 (numerical analysis: Gauss quadrature and stop 43's polytopes as sphere rules, conjugate gradients stopping at stop 41's eigenvalue counts, Newton and secant orders, Chebyshev interpolation and Lebesgue constants, Kepler integrators, Hilbert matrices; N2 and N5 failed on bounds I had not derived): docs/stop-52-report.md, data/numerics/.
- Stop 53 (approximations and expansions: Remez and Chebyshev's minimal deviation, Bernstein's constant, Gibbs and Fejer, lattice quantizers' second moments from stop 1's polytopes and by Monte Carlo, Pade approximants of e^x, Archimedes's and Huygens's polygons): docs/stop-53-report.md, data/approx/.
- Stop 54 (harmonic analysis on Euclidean spaces: Poisson summation on stop 7's lattices and their duals, E8's shells as 240 sigma_3, Gauss's circle problem, Fourier transforms of stop 1's polygons, Hermite functions and Heisenberg, Gauss sums, polygons tending to the disk; H3 failed on too early a window): docs/stop-54-report.md, data/fourier/.
- Stop 55 (integral transforms: Radon transforms and back-projection of stop 1's polygons, Cauchy's mean width and mean shadow for stop 1's polygons and solids, Abel, Talbot's Laplace inversion, Mellin and zeta from stop 54's theta, Hilbert and Kramers-Kronig; T1 failed on my back-projection setup): docs/stop-55-report.md, data/transforms/.
- Stop 56 (mathematical logic and foundations: Sturm counts of exact characteristic polynomials = stop 41's eigenvalue counts, my DPLL solver colouring stop 1's graphs and counting colourings, busy beavers, Ehrenfeucht-Fraisse games on linear orders, random 3-SAT near its threshold, the zero-one law's first extension axiom): docs/stop-56-report.md, data/logic/.
- Stop 57 (order and lattices: Eulerian face lattices of 25 of stop 1's polytopes, the weak order on permutations (stop 49's permutohedra), Sperner widths of the Boolean cube, Young's lattice with stop 7's partitions and hook lengths, Tamari intervals, Farey sequences and Ford circles): docs/stop-57-report.md, data/order/.
- Stop 58 (general algebraic systems: Todd-Coxeter rebuilding stop 1's 25 Coxeter groups from their presentations, Poincare polynomials from stop 1's degrees, Latin squares, labelled semigroups, free distributive lattices against stop 50's Dedekind numbers, Steiner quasigroups = stop 5's triple systems): docs/stop-58-report.md, data/algebras/.
- Stop 59 (general; the atlas as a collection: predictions committed before code for all 58 stops, all 58 judges re-run byte for byte, the source record's bookkeeping, the join graph between stops (stop 1 named by 52 reports; C4 failed on two forward references), a catalogue of 563 tables): docs/stop-59-report.md, data/collection/.
- Stop 60 (history and biography: the people in the Borrowed sections dated from the local Wikipedia, Archimedes to Viazovska, median born 1878, Gauss borrowed most, the atlas's order unrelated to history's; H6 failed: surname lookups find the wrong person about 12% of the time): docs/stop-60-report.md, data/history/.
- Stop 61 (mathematics education: the atlas as a course, a prerequisite graph from the reports; every stop leads back to stop 1, 53 directly; the longest chain runs through 28 stops; the plain-language sections read only slightly more easily; E3, E4, E5 failed). The route through the 63 MSC2020 areas is complete (area 52 was part of stop 1's start block).
- docs/sources.md: every item taken from memory, with the source it was checked against.
- docs/hubs/hub-structure.html: an interactive page on the hubs (the joins between stops, where 13 recurring objects and ideas are mentioned, and whether the mentions follow the joins); made by scripts/hubs_data.py, data in docs/hubs/hub-data.json.
- docs/shapes/hub-shapes.html: the 27 hub shapes drawn in their Coxeter planes, a passport of every value the stops stored about each, and four checks (S1 to S4, all held; predictions in docs/shapes/predictions.md); data in data/shapes/.
- docs/shapes/shape-explorer.html: an explorer of how 31 shapes relate (facets, duals, corners inside, shared groups), drawing one shape inside another; 7 checks, 5 held (docs/shapes/relations-report.md); data in data/shapes/relations.json.
- docs/pascal/pascal-cube.html: a prime looks at the cube (the layers of the n-cube are Pascal's triangle; which primes divide them and why, as rotations of the cube); 10 checks, all held (docs/pascal/report.md); a second round on how many times (smallest orbit of the cube's Sylow p-subgroup = p^carries), 4 checks, all held (docs/pascal/carries-report.md); and a third on carries as levels of each prime's forest of blocks, docs/pascal/forests.html, 9 checks, all held (docs/pascal/forests-report.md), with where skipped shuffles go (docs/pascal/trading-report.md, 4 of 4 held); and the permutohedron's layers, docs/pascal/orderings.html (9 of 10 held, M7 failed; Euler's pentagonal numbers explain it, docs/pascal/orderings-report.md; the remaining excess measured, docs/pascal/excess-report.md, E2 failed, amendment held); and boxes between the two shapes, docs/pascal/boxes.html (4 of 4 held: symmetry explains every prime only for cubes, docs/pascal/boxes-report.md); data in data/pascal/.
- docs/symmetry/sharing-report.md: do less symmetric shapes share fewer numbers across fields? In the fair comparison (tables that asked both kinds the same questions) no: both checks failed; the hub pattern comes from which questions were asked of which shapes. Data in data/symmetry/.
- docs/symmetry/spectral-report.md: which shapes make control, elasticity and mechanics agree: control and elasticity exactly when the ringed nodes form one orbit under the diagram's symmetries (92 of 373 shapes, 69 of them not regular); mechanics on simple shapes other than simplices.
- docs/symmetry/vibrations-report.md: why simple shapes make the slowest spring vibration equal lambda_2 (3 of 3 held): symmetric movements see springs as plain links; simple corners set a floor that a symmetric tension reaches; open: why lambda_2 is always symmetric.
- docs/symmetry/beyond-report.md: why lambda_2 is always symmetric, and what happens outside the catalogue (17 of 18 checks held; one control failed, kept): the slowest symmetric vibration draws a convex copy of the shape, only one symmetric network matrix kills it, and Izmestiev's theorem then makes every other vibration faster; mirrors are not needed, products keep only one piece, Catalan solids hold, non-convex links fail; open: 10 shapes where P holds beyond the argument. Literature check, docs/symmetry/beyond-literature.md: the all-rings case was known (2013, 2024); the argument answers Winter's Question 3.20 (2021 thesis) for every Wythoffian polytope, and four slowest drawings answer his Question 3.19 in the negative.
- docs/symmetry/open-report.md: why the 10 open shapes hold anyway (7 of 7 held, two only partly tested): plain weights starve nothing; the only rival ever seen is a bottleneck (clusters of corners moving against each other once the edges between them are weakened) — the grand antiprism fails only when its ring-joining edges drop below 0.146 of the others, the 4D orbits only when 4 of 6 edge kinds are starved ~100x.
- docs/symmetry/slowest-drawing.html: each shape next to its slowest-vibration drawing (34 shapes, rotatable, blend slider): convex copies for the catalogue and mirror-free shapes, flat for products, creased for Catalan solids, the convex twin for stars; plus the grand antiprism's weight triangle and the three-step argument (docs/symmetry/drawings-report.md, 3 of 3 held).
- docs/symmetry/convexity-report.md: why the slowest symmetric drawing stays convex without mirrors: for orbits of rotation groups a Perron-Frobenius for cones (each edge kind's projection keeps the chamber inside itself, a regression lemma checked on all 23 groups to rank 8); for 2-dimensional field spaces the drawing is a positive mix of two degenerate boundary drawings; for Catalan solids the edges between corner kinds are acute. Failures kept: K2 (8 starved trials on the wall), K4 first run (a bug, fixed), K5 (condition too strong), KA1.
- docs/symmetry/izmestiev-high-report.md: the argument's last step in dimensions 5-8 (317 shapes, one corner by symmetry): Izmestiev's matrix of every slowest drawing is lambda_2 I - L, one positive eigenvalue and corank d everywhere, uniform shapes equal only under the one-orbit rule (4 of 4 held; I2's first run failed on eigenvalue counting, fixed by a registered deflation test).
- docs/symmetry/note/wythoff-theta2.pdf (source .tex beside it): the careful write-up. Theorem A (every Wythoffian polytope of an irreducible reflection group is combinatorially equivalent to a theta2-spectral polytope; any edge weights; answers Winter's Question 3.20 for Wythoffian polytopes), Theorem B (Perron-Frobenius for cones on rotation-subgroup orbits; snub polyhedra under stated hypotheses), Proposition 4.1 (Izmestiev's matrix of every Wythoffian polytope in closed form; such a polytope is theta2-spectral exactly when that matrix is constant on edges), Theorem D (Question 3.20 in dimensions up to 4), Proposition C (exact computer-checked certificates for four examples, the grand antiprism and the A4+, B4+, F4+ orbit polytopes: Winter's Question 3.19 answered in the negative), and the computational evidence. Draft by Michael Kerr and Claude, revised after an independent review.
- docs/symmetry/note/typeb-shoji.pdf (source .tex and typeb-refs.bib beside it): the second note, a draft. Orbit harmonics for the hyperoctahedral group are Shoji's modules (Theorem A, using Kato's proof of Shoji's conjecture when there are zero coordinates); Theorem B (without Kato: no zero coordinate, one nonzero absolute value, and the extreme pieces); Lemma D (antisymmetrization: the block rule's double partition is the admissible one of largest degree); Lemma 5.1 (Achar-Henderson's generalised Hall polynomials for these orbits are ordinary Hall polynomials), giving the closed form Frob R_X = H~_nu[X + qY; q^2] with H~_kappa -> H~_{kappa u (z)} in X and Proposition C (the value at q = 1 is the permutation character, extending Liu-Shoji); negative Hall coefficients for unions of orbits, already for z = 0; the computational evidence. Revised after an independent review (no errors in the proofs; attribution to Liu-Shoji, Kato's label dictionary and framing fixed). References checked against sources (typeb-references-audit.md).
- docs/symmetry/review-report.md: the note's independent review and checks of its claims (4 of 4 held; RV3's first run failed on a check bug, kept, amendment held): the closed form of Izmestiev's matrix (224 cases, error 2.5e-13), every Wythoffian polytope is the slowest drawing of its graph for explicit weights, and for uniform shapes the exact criterion S m proportional to 1 matches the one-orbit rule on all 373.
- docs/symmetry/certificate-report.md: the exact certificate for the grand antiprism (6 of 6 held): theta2 = (b + sqrt Delta)/2 over Q(sqrt5, sqrt Delta) with multiplicity exactly 4 (exact inertia), all 320 facets verified exactly and complete, the same face lattice as the grand antiprism, and two different Izmestiev edge entries (ratio 1.5691705...).
- docs/symmetry/certificate-4d-report.md: the same exact certificate for the orbit polytopes of the rotation groups of A4, B4, F4 (18 of 18 held): theta2 = 3 + sqrt13, and roots of t^4 - 8t^3 - 7t^2 + 50t + 40 and t^4 - 8t^3 - 10t^2 + 44t + 14; multiplicity exactly 4 (inertia in blocks by the even sign changes); same facets as the seed's hull (so (E) and (H) hold at these points); Izmestiev entry ratios exactly 2, 2.1082..., exactly 2.
- docs/symmetry/factor2-report.md: why the factor 2 is exact (4 of 4 held): for orbit polytopes of rotation groups in rank 4, Izmestiev's per-corner total on edges of type ij is 4 a_k a_l / (b_k b_l |det(s_m p)|) (a = distances to the walls, b = heights along the fundamental weights), so it factors as x_i x_j with x_i = b_i/a_i; checked to 6e-15 at 80 random points of A4, B4, D4, F4 and exactly at the certified points; the diagram flip of A4 and F4 makes the totals of types 12 and 13 equal, and a corner has two edges of type 12 but one of type 13.
- docs/symmetry/snubs-report.md: Winter's Question 3.20 answered in dimensions up to 4 (Theorem D of the note): every irreducible convex uniform polytope of dimension <= 4 is combinatorially equivalent to a theta2-spectral polytope. Exact certificates for the snub cube (theta2 = 1 + sqrt7), the snub dodecahedron (phi + sqrt(6 + sqrt5)) and the snub 24-cell (2 + 2 sqrt7), the {p}x{p} duoprisms, Theorem A and the grand antiprism, with the Conway-Guy/Moller classification (4 of 4 held); none of the uniform snubs is itself theta2-spectral.
- docs/symmetry/rankd-report.md: the closed form of Izmestiev's matrix in every rank d >= 3 (note's Proposition 6.3): per-corner total T_ij = 2^(d-1)/(d-2)! * prod_{k not in {i,j}} a_k/b_k / |det(s_m p)|, checked to 1.4e-14 at 44 points of 11 groups of rank 4-6 (incl. E6) and in rank 3; explicit weights c = T/nu make every such orbit polytope the slowest drawing (Corollary 6.4); plain weights are in that family only in rank 3 and for D4. 3 of 4 held: the rank-3 control FAILED (the formula holds there too; kept).
- docs/symmetry/structure-report.md: hypotheses (E) and (H) PROVED (note's Proposition 5.2): for every point p of the open chamber, <p - wp, v> >= 2 (v = sum omega_k/a_k) with equality exactly at simple reflections; the tangent cone of conv(W+ p) is cut out by 2d explicit half-spaces with extreme rays r_ij^(+-1)p - p; so the edges are G+ and the facets are the reflection simplices and the parabolic orbit cells, independent of p. Exact check of the key inequality over all of W (up to 3,840 elements); edges right at 300 scan points incl. near the walls; the registered floating-point facet count FAILED twice near the walls (Qhull), kept.
- docs/symmetry/lean-report.md: Lean 4 (with mathlib) as a second check of the note's proofs (5 of 5 held, and the control): 13 statements registered before any proof and proved in lean/: the tangent cone and its vertices (Proposition 5.2(ii)), the key inequality given that reduced words give positive roots (5.2(i)), Lemma 3.3 and Proposition 4.1(i), and the algebra from Proposition 6.3 to the factor 2 (Corollary 6.5). Only the three standard axioms are used. Lean's kernel and the independent checker nanoda accept the proofs and everything they depend on (32,213 declarations). Tampered copies are caught: a wrong proof is rejected by both, and a stray axiom by nanoda and an axiom scan. No Lean file uses `sorry` (Michael's rule). No error was found in the note; two divisions it left unjustified (m_i >= 1, b_k > 0) are now justified in its text.
- docs/symmetry/leads-report.md: two patterns noticed in the stored data, explained (11 of 11 held). For star-shaped diagrams (one node joined to commuting leaves: every rank-3 group, and D4), the leaf combinations orthogonal to the centre form an eigenspace of the snub operator with eigenvalue (k^2 - k - 4)/2, which is -1 for the three 3D snubs; on the remaining plane the operator depends only on k and the Gram determinant D, so theta_2 = 2 - 4D + sqrt(9 - 8D) for every 3D snub (sqrt5, 1 + sqrt7, phi + sqrt(6 + sqrt5)). Folding a star keeps D, and D4 and B3 both have D = 1/4, where the three-leaf operator is exactly twice the two-leaf one: hence theta_2(snub 24-cell) = 2 theta_2(snub cube). Checked as exact polynomial identities (k = 1-5), on the actual graphs, and against three controls (antiprisms, folding without a star, random stars). The -1 drawings are an octahedron, a cube and an icosahedron.
- docs/symmetry/lean-star-report.md: the star theorem proved in Lean for every number of leaves (LS1-LS5 held): 9 statements registered first as Prop definitions (no placeholder proofs, commit ec2de9a), then proved; the snub operator of a star is s_c X + X s_c + (X^2 - kI)/2 with X the sum of the leaf reflections, which gives the forced eigenvalue (k^2 - k - 4)/2 (the -1), the plane matrix M(k, D) and its shift identity, the closed form 2 - 4D + sqrt(9 - 8D), and the factor 2 between the snub cube and the snub 24-cell. Writing the statements caught an error in the leads' derivation (merged cosines add only when equal, as in foldings; nothing changes). The note now has it as Proposition 7.2.
- docs/symmetry/galois-report.md: Galois twins (6 of 6 held): every conjugate of theta_2 is an eigenvalue of the same graph and draws it again. Only theta_2's drawing is convex; the icosahedron's -sqrt5 twin is the great icosahedron; the snub cube's 1 - sqrt7 twin keeps its faces but its vertex figures wind twice; the snub dodecahedron has four twins sorted by two switches (conjugating within the representation makes vertex figures wind twice; flipping sqrt5 turns pentagons into pentagrams). Edge-length ratios are exact elements of Q(theta_2) that conjugate with the drawings (denominators up to 488,839 for B4+). The twins are not the uniform star snubs.
- docs/symmetry/galois-twins.html: the Galois twins side by side (icosahedron, snub cube, snub dodecahedron), rotatable, with faces filled so the pentagrams show; made by scripts/galois_page.py from data/symmetry/galois_drawings.json and galois_checks.json.
- docs/symmetry/ladder-report.md: the ladder, stage 1 (3 of 4 held). Written as polynomials in the corner coordinates, the slowest vibration of every one of 372 Wythoffian shapes has degree equal to an exponent of its group (the r'-th exponent whose invariant the ring symmetries fix), with its energy in exactly the predicted layers; predicted from group data alone (Theorem A + Solomon's theorem). The guess that rung 2 is always pure quadrics failed in 23 type-A shapes, where the quadrics contain a copy of the coordinates. 46 of the 92 one-orbit shapes have the whole ladder in order (cubes, simplices, cross-polytopes, Johnson and halved-cube graphs, the Gosset polytopes, 24-cell, 600-cell).
- docs/symmetry/ladder2-report.md: the ladder, stage 2 (1 of 3 held; the failures give the right laws). In 2,438 of 2,438 tests every copy of every representation sits at one of its fake degrees, never before the j-th (a theorem: free covariant modules); the copies are exactly the first fake degrees 90% of the time, later otherwise (most in A6, A7; none in A3, A4, B3, B4, H3). Vibrations stay inside their representation's copy layers and use all of them 98% of the time. Proved and verified: the 16-cell's, 24-cell's and 600-cell's whole ladders follow the McKay graph; the 288-cell's ladder is in order exactly for edge-weight ratio >= (4 + 2 sqrt2)/3, its lambda_2 is the coordinates for ratio >= (4 - 2 sqrt2)/3.
- docs/symmetry/ladder3-report.md: the ladder, stage 3 (2 of 2 held). In all 155 type-A shapes (1,459 shape-representation pairs, including A8) every representation lambda occurs in polynomial layer k exactly [q^k] K~_{lambda mu}(q) times, the cocharge Kostka-Foulkes polynomial of the corner's coordinate pattern mu (Garsia-Procesi: the graded corners are the cohomology of a Springer fibre). This predicts all 124 type-A late copies of stage 2; late copies first appear at n = 6, mu = (2,1,1,1,1).
- docs/symmetry/ladder4-report.md: the ladder, stage 4 (1 of 2 held). With Chevie's Green functions: type A's graded corners equal the Springer fibre's cohomology in all 155 shapes, but beyond type A only for some Levis. By Carrell's theorem every mismatch proves the restriction H*(B) -> H*(B_u) is not onto: non-surjective classes found in E6 (D4, A4, A3+A1, A3), E7 (A6, D5, A5'), E8 (D7) and type D ((4,4,1,1), (5,5,2,2), ...); in type D the matches have Jordan parts differing by at most 2. 70 of 127 type-B shapes, every n-cube among them, match neither SO nor Sp.
- docs/symmetry/ladder5-report.md: the ladder, stage 5, the purity puzzle (both predictions failed narrowly). 86 of the 89 vibrations that were purer than expected blend as soon as the corners move or the edges are reweighted, so their purity is a coincidence of the uniform shape. The exceptions are structure: in E6 with rings 1, 2, 5 one vibration is a joint eigenvector of all edge operators; in F4 with rings 1, 3 a degeneracy between two representations survives every weighting.
- docs/symmetry/ladder6-report.md: the ladder, stage 6, the order problem (2 of 3 held). The coordinate representation has the smallest reflection Casimir (h) in all 15 groups; a trace formula gives every representation's mean frequency exactly. Polynomial degree on the corners orders the rungs best (median Kendall tau 0.98, best in 220 of 266 shapes); group Casimirs order rung 2 exactly in types A and E6 (128 of 128 shapes) but fail where Galois twins or two reflection lengths exist (H3, H4, B, F4).
- docs/symmetry/exponent-law.md and exponent-law-report.md: the exponent law PROVED (4 of 4 held). For every catalogue shape the slowest vibration, as polynomials in the corner coordinates, has degree exactly the r'-th even exponent of the group, with energy in exactly those layers. Proof: Theorem A + Solomon's theorem + averaging + Schur orthogonality; general position by Vandermonde for types A, B, D (Lean, no sorry) and by exact certificates over Q, Q(sqrt2), Q(sqrt5) for E6-E8, F4, H3, H4; no accidental zeros at unit weights by exact gcds and Sturm counts.
- docs/symmetry/ladder7-report.md: the ladder, stage 7, why degree orders the ladder (5 of 7 held). Proved: the mean law
  (degree-k harmonics have mean frequency delta(1 - P_k(alpha)) on every uniform polytope), the spread law (variance =
  delta^2 sum a_{k,m}(alpha) mu_m from the vertex figure's moments, by Gegenbauer's addition formula), exactness iff zero spread
  (so a vertex figure that is a t-design gives exact rungs up to degree t: the 600-cell's first six, the Gosset polytopes'),
  and lambda_2 <= delta(1 - alpha) with equality exactly for the 92 one-orbit shapes. Failed and kept: 'no special angles'
  (cross-polytopes, tetrahedron, cube and icosahedron are exact beyond their design strength because a Gegenbauer factor
  vanishes at their edge angle) and 'no accidental 2-designs' (B6 and B8 ringed at the middle weight, a family: n = 2k).
  All 46 complete ladders are Gelfand pairs; separated degree bands never invert.

## Running

`uv sync`, then the commands in each report, one process at a time.

The Lean proofs are in `lean/`: with [elan](https://github.com/leanprover/elan) installed, run `lake exe cache get` in
`lean/` once, then `lean/check.sh` (about 80 seconds; leanchecker needs up to ~20 GB of memory).

Three scripts read large files that are not in the repository. Put them (or links to them) under `data/external/`, or
point to them with environment variables:
- docs/symmetry/exponent-law-all-report.md: the exponent law for every Wythoffian polytope (2 of 5 held). All 482 exceptional
  ring sets and 3,020 classical ones (rank <= 9) decided exactly without building any polytope. Holds in E6, F4, H3, H4, in E7
  and E8 but for three ring sets, and in 3,003 classical ones. Failures kept and explained: E7's 3A1 face (gradients at F4's
  degrees, slowest vibration of degree 11), an equal-ring-value accident in E7, and 14 shapes where S·(2m) ∝ 1 makes the
  coordinates the slowest vibration (type A: exactly when mu_{b-1} - mu_{b+1} is linear in b). Type A reduces to a weighted path.
- docs/symmetry/oddities-report.md: the two structural oddities of stage 5 (1 of 3 held). No hidden symmetry: the
  edge-coloured graphs of F4:1010 and E6:110010 have exactly W's automorphisms (controls right). Each edge kind is a copy of
  one face with few eigenvalues (triangle, cuboctahedron; segment, 16-cell, 4-simplex), so the oddities are joint eigenspaces
  of the kind Laplacians. Counting in multiplicity spaces forces 29 of F4's 46 degenerate dimensions. The other 17, and E6's
  81-dimensional joint copy (where L1 and L5 commute but E1(0) and E2(6) still meet in a line), are open coincidences.
- docs/symmetry/exotic-report.md: type B and Kato's exotic Springer theory (6 of 7 held; the failure was a faulty test,
  replaced by a second registration). Exotic Green functions from Chevie's Lusztig-Shoji solver match every type-B shape's
  graded corners: full characters for all 87 shapes with n <= 6 (each matches exactly one orbit), Hilbert series for all 127
  with n <= 8, including the 70 where SO(2n+1) and Sp(2n) fail. The orbit rule, read at n <= 6, held on all 40 of B7 and B8.
- docs/symmetry/exotic-proof-report.md: the proof attempt (C1, C3 held; C2 complete to n = 9, n = 10 not computable here).
  Theorem: with no zero coordinate the graded corners are H~_nu[X + qY; q^2] (a free extension by squarefree sign monomials
  over type A's Garsia-Procesi ring in the squares). This equals the exotic Lusztig-Shoji row (empty; nu) for all 93
  partitions with n <= 9, so the type-B statement is proved there. Zero blocks reduce to point sets of squares (Proposition
  T2, dimensions checked); the middle terms are open.
- docs/symmetry/exotic-proof-2-report.md: part 2 (D1, D3 and the control held; D2 found in the literature). n = 10 computed
  mod p (42 of 42 rows agree; the modular route reproduces all 142,346 entries for n <= 9). The identity for every n is
  Liu-Shoji's Lemma 3.4 (arXiv:1501.05996), resting on Achar-Henderson's Proposition 5.8 and Theorem 5.2 (with their
  corrigendum) and Macdonald; the registered route via their Proposition 4.6 gives it with no degree shift. Zero blocks: all
  56 ring sets with n <= 6 (12 beyond the catalogue, up to 23,040 corners) match the block rule's exotic row exactly, by T2 and
  exact mod-p orbit harmonics. Read: Frob = sum g^xi(q^2) H~_theta[X; q^2] H~_psi[qY; q^2] with Achar-Henderson's
  generalised Hall polynomials (counts agree at q = 2, 3, 5); positive in 47 of 56, a q - 1 term in 9.
- docs/symmetry/exotic-proof-3-report.md: part 3, the corners' rings are Shoji's modules (M0-M3 all held). Lemma L
  (antisymmetrization over the reflection subgroup of f_xi) puts Shoji's Specht polynomial in the corners' harmonics for every
  shape, so R_X maps onto Shoji's module R^xi; the needed placement is the block rule. Identity (I), the exotic row at q = 1 =
  Ind from S_nu x W(B_z), proved for every n from Achar-Henderson's Proposition 5.8 by a torus fixed-point count (checked to n =
  10, 408 of 408). With Kato's theorem (Shoji's conjecture for type B) R_X = R^xi for every shape and n; without it for no zero
  block (socle argument) and for all 116 ring sets with n <= 6 (exact derivative closures).
- docs/symmetry/exotic-proof-4-report.md: part 4, what holds without Kato's theorem (CK1 27/27, CK2 111/111 held): every shape
  with one nonzero block (each piece of T2 is one orbit; Achar-Henderson's count is 1 or 0), and in every shape the characters
  with |beta| = 0 or |beta| >= n - z. The middle pieces with two or more blocks need a type-A identity for unions of orbits that
  cannot be a direct sum of shifted orbit rings; left open.
- docs/symmetry/typeD-report.md: type D, stage 1 (PD1 31/31 held, PD2 0/28 FAILED). With a zero coordinate a D_n-orbit is a
  B_n-orbit (type B covers it). Without one, X_D is half of X_B and its ring splits over complementary sign patterns {S, S^c}, each a
  two-generator filtration on the squared points (checked against the catalogue's Hilbert series, now complete for the 12
  unsaturated shapes). The guess R_XD = R_XB/(x1...xn) fails from n = 4 on; the pieces are often the lower half of type B (the
  demicubes exactly) but not always. Characters are the next stage.
- docs/symmetry/typeD-2-report.md: type D, stage 2 (E1, E2 held). For n odd the ideal of a half orbit is W(B_n)-stable (the two sign
  patterns of a pair live in degrees of different parity), the odd demicubes are Shoji modules ((n+1)/2; (n-1)/2), and 18 of 27 odd
  half orbits have exactly an exotic row's character (so, with Kato, are Shoji modules), always with lambda' + mu' = nu. For n even
  (n = 4, 6), up to the swap (alpha; beta) <-> (beta; alpha), the half orbits match induced exotic rows exactly when nu is not very
  even (14 of 20); the very even ones are where type D splits. The rule nu -> xi' is open.
- docs/symmetry/typeD-3-report.md: type D, stage 3 (T1-T3 held, T4 15/20 and T5 11/13 FAILED, kept). The rule: among the orbits
  xi' = (lambda'; mu') with lambda' + mu' = nu, take those with the largest b(xi') not exceeding 2n(nu) + floor(n/2) (the lower
  half's top degree). For odd n it gives the top degree and top piece exactly and decides when the ring is a Shoji module (55 of
  55 ring sets, 28 out of sample at n = 7 and 9, including predicted three-way ties). For even n it gives the top degree and top
  dimension in 40 of 40 (swap classes identified, self-swaps halved), but below the top the ring is not always a restricted Shoji
  module ((5,2,1), (6,1,1) at n = 8), and very even (6,2) has a mixed maximal set.
- docs/symmetry/typeD-4-report.md: type D, stage 4 (G1 55/55 held). For odd n the half-orbit ring is generated by its top degree:
  the derivative closure of the top piece has the ring's dimension in every sign-pattern size and degree. With one maximizer the
  ring is Shoji's module R^xi' as a ring, without Kato's theorem (31 ring sets); with ties it is generated by the tied V^xi' (24).
  Read after the run: the tied characters are the inclusion-exclusion of their rows over joins (the larger lambda' part by part),
  24 of 24. On Xi(nu), b(xi') = 2n(nu) + |mu'|, so the rule picks the largest |mu'| <= floor(n/2).
- docs/symmetry/typeD-5-report.md: type D, stage 5 (J1 32/32, J2 42/42, J3 32/32 held). The join rule, registered after
  stage 4, held on 32 new odd ring sets (n = 9 with |Y| up to 2,520; n = 11, the first test there, including four-way ties at
  (8,2,1) and (7,3,1)), with B11's exotic rows computed mod p and checked against part 2's closed form. As subspaces, H^xi ∩ H^eta
  = H^{xi v eta} for all 42 pairs of tied maximizers (Kato-free), and every ring is generated by its top degree (87 odd ring sets
  with stage 4).
- docs/symmetry/typeD-6-report.md: type D, stage 6 (K1 11,248/11,248, K2 808/808, K3 182/182 held). The lattice law for Shoji's
  modules on all of Xi(nu) (81 nu, n = 2..11, |Y| <= 840, both primes): H^eta in H^xi exactly when xi < eta, H^xi ∩ H^eta =
  H^{xi v eta}, inclusion-exclusion on antichains. Read: the graded pieces add up to 2^n |Y|, their dimensions are symmetric under
  (lambda'; mu') -> (mu'; lambda'), and for nu = (n) H^{(a; n-a)} is the span of the squarefree monomials of degree <= n - a.
- docs/symmetry/typeD-7-report.md: type D, stage 7 (C1-C3 held). A proof, for every n, that xi <= eta in Xi(nu) implies f_eta in
  H^xi (so H^eta in H^xi, R^eta a quotient of R^xi, and H^{xi v eta} in H^xi ∩ H^eta). Every cover raises one block of equal parts
  and moves its coordinates from a B-column to a D-column; differentiating once in each and alternating gives c f_eta with
  |c| = (i-1)!(j-i+1)! prod (2t+1). So the whole lattice law holds when Xi(nu) is a chain (at most two part sizes, differing by
  one). Checked exactly: 25,418 covers (n <= 16), 21 local identities, 122 covers on the real root products (n <= 6).
- docs/symmetry/typeD-8-report.md: type D, stage 8 (P1 333/333, P2 338/338, P3 47/47 held). The graded pieces G_xi = H^xi / (sum
  over the covers) of Xi(nu), n <= 8: every H^xi has its exotic row's character (Kato's theorem, checked without it), and
  ch G_{xi*} = q^{|lambda'|-|mu'|} (eps x ch G_xi) under the swap xi* = (mu'; lambda'). Read: the pieces are multiplicity-free exactly
  for nu with at most two rows or nu = (a,1,1); the top piece for two rows is described exactly.
- docs/symmetry/typeD-9-report.md: type D, stage 9 (Q1 338/338 held). The other half of the order law, for every n: f_eta in H^xi
  only if xi <= eta. At the top y-degree n(nu), H^xi's pieces have only constituents (alpha inside mu', gamma containing lambda'),
  since only sign-coordinate derivatives keep that degree. With stage 7, H^eta is inside H^xi exactly when xi <= eta.
- docs/symmetry/typeD-10-report.md: type D, stage 10 (V1 36/36, V2 3,563 labels held). For two-row nu = (a, b) the bottom is
  sum_e q^{2e} s_{(n-e,e)}[X + qY], graded multiplicity-free (proved), so the lattice law is equivalent to every label having a
  level; computed for every two-row nu with n <= 12, extending stage 6 to n = 12.
- docs/symmetry/typeD-11-report.md: type D, stage 11 (W1 3,227/3,227 out of sample, W2 336/336 held). A closed formula for the
  level: chi^(alpha;beta) at y-degree e lies in H^xi exactly when lambda'(xi) <= (min(alpha1, a - beta1 + t), min(alpha2 + t,
  b - beta2)), t = b - e. At t = 0 it is stage 9's lemma, sharp.
- docs/symmetry/typeD-12-report.md: type D, stage 12 (Z1 2,980/2,980, Z2 3,563/3,563, Z3 930/930 held). Proof, for every n, of
  the two-row level formula, and so of the whole lattice law (K2, K3) for two-row Jordan types. "Only if": H^xi is the W-span of
  products of column derivatives, bounded by the Pieri rule. "If": a product of Specht polynomials times a pool-symmetric factor,
  built from the right column derivatives, spans exactly the label. Kato-free.
- docs/symmetry/typeD-13-report.md: type D, stage 13 (Y1 and Y2 3,563/3,563; Y3 1,384,061 labels of 400 nu to n = 40; Y4 held;
  control C1 failed in all 36 nu, as predicted). Proof, for every n, of the swap twist ch G_{xi*} = q^{|lambda'|-|mu'|} (eps x
  ch G_xi) for two-row Jordan types: each label's level in closed form, and an explicit involution on labels. Corollaries: the
  pieces are multiplicity-free, the end pieces are explicit, and for odd n the half orbits' sum over M(nu) has half the bottom's
  dimension. Added to the third note as Proposition 4.4.
- docs/symmetry/typeD-14-report.md: type D, stage 14, beyond two rows (E1 45/45, E2 333/333, E3-E5 135/135 nu with n <= 10).
  The computed graded pieces sum to the bottom, so every copy of a repeated label has a level, and the whole lattice law holds on
  stage 8's range. The law is equivalent to sum_xi dim G_xi <= |X|. Moebius sums of exotic rows are nonnegative, satisfy the swap
  twist, and are multiplicity-free exactly for two rows or (a, 1, 1), for every nu with n <= 10. Reads: repeats start at three
  rows; in (a, 1, 1) the copies come in pairs one singleton column apart.
- docs/symmetry/typeD-15-report.md: type D, stage 15, the family (a, 1, 1) (F1 11,100/11,100 out of sample for a = 5..10,
  F1' 960/960, F2-F4 held). The route rule [H^(t,s) : chi] = min(m, R) gives every module's multiplicities; it places the two
  copies of each repeated label, and with it the lattice law holds from the closures for n <= 12.
- docs/symmetry/typeD-16-report.md: type D, stage 16 (Z1 4,368/4,368, Z2 31,460/31,460 to n = 16, Z3 384/384, Z4 1,625/1,625).
  PROOF of the (a, 1, 1) route rule for every a, Kato-free: a fixed-degree model (1, y_p - y_q, (y_q - y_r)(10y_p - 3y_q - 3y_r),
  the Vandermonde), Pieri for the upper bound, explicit highest-weight vectors for the lower bound. Corollary: the lattice law for
  every (a, 1, 1).
- docs/symmetry/typeD-17-report.md: type D, stage 17, the frontier (G0 26,386/26,386 and G2 1,072,340/1,072,340 held; G1 FAILED,
  866,606 of 1,045,954). The general route count is an upper bound for every nu with n <= 10; min(m, R) is special to two rows and
  (a, 1, 1). Smallest failures: the top of (2,1,1,1) and the orbit ((1,1,1);(1,1)) of (2,2,1).
- docs/symmetry/typeD-18-report.md: type D, stage 18 (K1 7,163/7,163 held; K2 23,072/23,605 failed). The general fixed-degree
  model equals the closures for every nu with n <= 7, |Y| <= 840; the frontier's losses are Garnir-type relations, within blocks
  and across them.
- docs/symmetry/typeD-19-report.md: type D, stage 19 (L1 694,421/694,421, L2 12,222,737/12,222,737, L3 758/758 held). One level
  for every copy: bitableaux, block counts after Lascoux-Schuetzenberger reflections, joins. Every orbit with n <= 10 is
  reproduced, stage 17's remainder included (47% at a vector in the first block, 32% in one later block, 21% in several).
- docs/symmetry/typeD-20-report.md: type D, stage 20 (P1 187,432/187,432, P2 42,591/42,591 labels to n = 12, P3 1,335,030/1,335,030 on all 752 orbits at n = 11, P4 275/275 held). The first block: without degrees for every
  one-part orbit, the top orbit as a type-A identity, and the whole first block of every hook proved; the rule on a complete n = 11
  table.
- docs/symmetry/typeD-21-report.md: type D, stage 21 (W1 and W2 held on all 15,953,308 copies with 8 <= n <= 11). Exchanging a copy's two tableaux gives the level
  nu - L and the degree shift of the swap twist, copy by copy.
- docs/symmetry/typeD-22-report.md: type D, stage 22 (H1-H5 held: 54/54, 4,496,562/4,496,562, 55/55, 165/165,
  4,651,122/4,651,122). Every orbit of every hook proved: Goursat for the module, the reflection made concrete (where the single
  letter 2 sits), the shuffle recursion after the anchor, Pieri on both alphabets; the exchange proved for hooks.
- docs/symmetry/typeD-23-report.md: type D, stage 23 (S1-S11 held, among them (E) on all 30 two-column shapes at n = 13, 30,194,607
  copies, and Theorem 11's formula on 921 of 921 orbits). Identity (E), hence the top orbit, proved for every nu through a
  charge-free plactic identity; the first block proved for hooks and two long columns, and at d = 0, d >= nu_2 - 1 for every nu.
- `PRIMES_DATA`: a folder holding the table of primes below 10^10 as ten Parquet files, `primes-0000.parquet` to
  `primes-0009.parquet`, with the primes in increasing order in column `p` (stops 7 and 19). Default
  `data/external/primes`.
- `WIKIPEDIA_ZIM`: a Kiwix file of English Wikipedia; the checks used `wikipedia_en_all_maxi_2026-08.zim`
  (scripts/zim.py, stop 60, scripts/check_fvectors_wikipedia.py). Default
  `data/external/wikipedia_en_all_maxi_2026-08.zim`.

## Licence

Copyright 2026 PolyLabs Research.

- **Code** is under the [Apache License 2.0](LICENSE): `atlas/`, `scripts/` (the page templates included), `lean/`, and
  the JavaScript in the pages under `docs/`.
- **Everything else** is under [Creative Commons Attribution 4.0](LICENSE-CC-BY-4.0): the route, the predictions and
  reports, the pages, the note, and the data in `data/` and `out/`. Credit "PolyLabs Research, geometry-atlas" with a
  link to this repository.
- **Material from other sources** keeps its own licence: the MSC2020 classification (CC BY-NC-SA), the OEIS entries
  (CC BY-SA 4.0) and the pi-base extract (CC BY 4.0). [NOTICE](NOTICE) lists the files.
