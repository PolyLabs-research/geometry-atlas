# Route through the 63 MSC2020 areas, starting at Geometry (51)

Made by scripts/msc_route.py and scripts/msc_walk.py from data/msc/MSC_2020.csv.
Link = number of classes in one area whose description points at the other (both directions).
Each area is entered from the visited area it is most strongly linked to (maximum spanning tree from 51).
Walking order: depth-first, short branches first. Depth = steps from Geometry along the tree.

| Stop | Area | Name | Entered from | Link | Depth | Classes that carry the link (first three) |
|---|---|---|---|---|---|---|
| 0 | 51 | Geometry | start |  | 0 |  |
| 1 | 20 | Group theory and generalizations | 51 | 10 | 1 | 20B25 Finite automorphism groups of algebraic, geometric, or combi; 20E42 Groups with a BN-pair; buildings; 20F55 Reflection and Coxeter groups (group-theoretic aspects) |
| 2 | 22 | Topological groups, Lie groups | 20 | 12 | 2 | 20Gxx Linear algebraic groups and related topics; 20Lxx Groupoids (i.e. small categories in which all morphisms are ; 20F55 Reflection and Coxeter groups (group-theoretic aspects) |
| 3 | 43 | Abstract harmonic analysis | 22 | 9 | 3 | 22Exx Lie groups; 43Axx Abstract harmonic analysis; 22E30 Analysis on real and complex Lie groups |
| 4 | 40 | Sequences, series, summability | 43 | 3 | 4 | 40Jxx Summability in abstract structures; 40J05 Summability in abstract structures; 43A55 Summability methods on groups, semigroups, etc. |
| 5 | 05 | Combinatorics | 51 | 9 | 1 | 05B05 Combinatorial aspects of block designs; 05B25 Combinatorial aspects of finite geometries; 05B30 Other designs, configurations |
| 6 | 52 | Convex and discrete geometry | 05 | 9 | 2 | 05B35 Combinatorial aspects of matroids and geometric lattices; 05B40 Combinatorial aspects of packing and covering; 05B45 Combinatorial aspects of tessellation and tiling problems |
| 7 | 33 | Special functions | 05 | 5 | 2 | 05A10 Factorials, binomial coefficients, combinatorial functions; 05A15 Exact enumeration problems, generating functions; 05A30 q-calculus and related topics |
| 8 | 11 | Number theory | 05 | 9 | 2 | 05A10 Factorials, binomial coefficients, combinatorial functions; 05A17 Combinatorial aspects of partitions of integers; 05B10 Combinatorial aspects of difference sets (number-theoretic,  |
| 9 | 15 | Linear and multilinear algebra; matrix theory | 11 | 5 | 3 | 11Exx Forms and linear algebraic groups; 11C20 Matrices, determinants in number theory; 11E88 Quadratic spaces; Clifford algebras |
| 10 | 19 | K-theory | 11 | 15 | 3 | 11Exx Forms and linear algebraic groups; 19Fxx K-theory in number theory; 19Gxx K-theory of forms |
| 11 | 55 | Algebraic topology | 19 | 15 | 4 | 19Lxx Topological K-theory; 19K33 Ext and K-homology; 19L20 J-homomorphism, Adams operations |
| 12 | 18 | Category theory; homological algebra | 55 | 19 | 5 | 18Gxx Homological algebra in category theory, derived categories a; 55Rxx Fiber spaces and bundles in algebraic topology; 55Txx Spectral sequences in algebraic topology |
| 13 | 57 | Manifolds and cell complexes | 55 | 17 | 5 | 55Mxx Classical topics in algebraic topology; 55Nxx Homology and cohomology theories in algebraic topology; 55Pxx Homotopy theory |
| 14 | 14 | Algebraic geometry | 11 | 39 | 3 | 11Dxx Diophantine equations; 11Fxx Discontinuous groups and automorphic forms; 11Gxx Arithmetic algebraic geometry (Diophantine geometry) |
| 15 | 13 | Commutative algebra | 14 | 33 | 4 | 13Nxx Differential algebra; 13Pxx Computational aspects and applications of commutative rings; 14Fxx (Co)homology theory in algebraic geometry |
| 16 | 16 | Associative rings and algebras | 13 | 14 | 5 | 13Dxx Homological methods in commutative ring theory; 13Jxx Topological rings and modules; 16Exx Homological methods in associative algebras |
| 17 | 17 | Nonassociative rings and algebras | 16 | 9 | 6 | 16Yxx Generalizations; 16S30 Universal enveloping algebras of Lie algebras; 16T20 Ring-theoretic aspects of quantum groups |
| 18 | 12 | Field theory and polynomials | 16 | 8 | 6 | 16Kxx Division rings and semisimple Artin rings; 12E15 Skew fields, division rings; 12G05 Galois cohomology |
| 19 | 32 | Several complex variables and analytic spaces | 14 | 51 | 4 | 14Jxx Surfaces and higher-dimensional varieties; 32Bxx Local analytic geometry; 32Jxx Compact analytic spaces |
| 20 | 30 | Functions of a complex variable | 32 | 7 | 5 | 32Jxx Compact analytic spaces; 32Nxx Automorphic functions; 30F10 Compact Riemann surfaces and uniformization |
| 21 | 58 | Global analysis, analysis on manifolds | 32 | 22 | 5 | 32Sxx Complex singularities; 58Axx General theory of differentiable manifolds; 58Jxx Partial differential equations on manifolds; differential op |
| 22 | 53 | Differential geometry | 58 | 14 | 6 | 53Cxx Global differential geometry; 58Dxx Spaces and manifolds of mappings (including nonlinear versio; 58Jxx Partial differential equations on manifolds; differential op |
| 23 | 81 | Quantum theory | 58 | 6 | 6 | 58E15 Variational problems concerning extremal problems in several; 81S40 Path integrals in quantum mechanics; 81T13 Yang-Mills and other gauge theories in quantum field theory |
| 24 | 83 | Relativity and gravitational theory | 81 | 6 | 7 | 81T30 String and superstring theories; other extended objects (e.g; 81T35 Correspondence, duality, holography (AdS/CFT, gauge/gravity,; 81V17 Gravitational interaction in quantum theory |
| 25 | 47 | Operator theory | 58 | 27 | 6 | 47Fxx Partial differential operators; 47Gxx Integral, integro-differential, and pseudodifferential opera; 47Hxx Nonlinear operators and their properties |
| 26 | 45 | Integral equations | 47 | 14 | 7 | 45Cxx Eigenvalue problems for integral equations; 45Gxx Nonlinear integral equations; 45Jxx Integro-ordinary differential equations |
| 27 | 34 | Ordinary differential equations | 47 | 16 | 7 | 34Gxx Differential equations in abstract spaces; 34Lxx Ordinary differential operators; 47Exx Ordinary differential operators |
| 28 | 37 | Dynamical systems and ergodic theory | 34 | 23 | 8 | 34Cxx Qualitative theory for ordinary differential equations; 34Dxx Stability theory for ordinary differential equations; 37Cxx Smooth dynamical systems: general theory |
| 29 | 70 | Mechanics of particles and systems | 37 | 10 | 9 | 37Hxx Random dynamical systems; 37Jxx Dynamical aspects of finite-dimensional Hamiltonian and Lagr; 70Gxx General models, approaches, and methods in mechanics of part |
| 30 | 46 | Functional analysis | 47 | 27 | 7 | 46Lxx Selfadjoint operator algebras (C^*-algebras, von Neumann (W^; 46Nxx Miscellaneous applications of functional analysis; 46Sxx Other (nonclassical) types of functional analysis |
| 31 | 28 | Measure and integration | 46 | 12 | 8 | 28Cxx Set functions and measures on spaces with additional structu; 46Gxx Measures, integration, derivative, holomorphy (all involving; 28A33 Spaces of measures, convergence of measures |
| 32 | 26 | Real functions | 28 | 13 | 9 | 26A21 Classification of real functions; Baire classification of se; 26A24 Differentiation (real functions of one variable): general th; 26A42 Integrals of Riemann, Stieltjes and Lebesgue type |
| 33 | 54 | General topology | 26 | 10 | 10 | 26A18 Iteration of real functions in one variable; 26A21 Classification of real functions; Baire classification of se; 26E25 Set-valued functions |
| 34 | 39 | Difference and functional equations | 26 | 5 | 10 | 26Dxx Inequalities in real analysis; 26A18 Iteration of real functions in one variable; 39B12 Iteration theory, iterative and composite equations |
| 35 | 35 | Partial differential equations | 58 | 31 | 6 | 35Jxx Elliptic equations and elliptic systems; 35Kxx Parabolic equations and parabolic systems; 35Lxx Hyperbolic equations and hyperbolic systems |
| 36 | 31 | Potential theory | 35 | 3 | 7 | 35J05 Laplace operator, Helmholtz equation (reduced wave equation); 35J30 Higher-order elliptic equations; 35Q15 Riemann-Hilbert problems in context of PDEs |
| 37 | 78 | Optics, electromagnetic theory | 35 | 3 | 7 | 35B27 Homogenization in context of PDEs; PDEs in media with period; 35Q56 Ginzburg-Landau equations; 35Q61 Maxwell equations |
| 38 | 76 | Fluid mechanics | 35 | 16 | 7 | 76Lxx Shock waves and blast waves in fluid mechanics; 35B27 Homogenization in context of PDEs; PDEs in media with period; 35K57 Reaction-diffusion equations |
| 39 | 86 | Geophysics | 76 | 7 | 8 | 86Axx Geophysics; 76U60 Geophysical flows; 76U65 Rossby waves |
| 40 | 85 | Astronomy and astrophysics | 76 | 3 | 8 | 76Yxx Quantum hydrodynamics and relativistic hydrodynamics; 76Y05 Quantum hydrodynamics and relativistic hydrodynamics; 85A30 Hydrodynamic and hydromagnetic problems in astronomy and ast |
| 41 | 49 | Calculus of variations and optimal control; optimization | 35 | 18 | 7 | 49Lxx Hamilton-Jacobi theories; 35B35 Stability in context of PDEs; 35F21 Hamilton-Jacobi equations |
| 42 | 93 | Systems theory; control | 49 | 11 | 8 | 49J27 Existence theories for problems in abstract spaces; 49J55 Existence of optimal solutions to problems involving randomn; 49K27 Optimality conditions for problems in abstract spaces |
| 43 | 91 | Game theory, economics, finance, and other social and behavioral sciences | 49 | 8 | 8 | 49N70 Differential games and control; 49N75 Pursuit and evasion games; 49N80 Mean field games and control |
| 44 | 62 | Statistics | 91 | 16 | 9 | 62Cxx Statistical decision theory; 62Pxx Applications of statistics; 91Bxx Mathematical economics |
| 45 | 60 | Probability theory and stochastic processes | 62 | 9 | 10 | 60Exx Distribution theory; 62Exx Statistical distribution theory; 62Hxx Multivariate analysis |
| 46 | 82 | Statistical mechanics, structure of matter | 60 | 9 | 11 | 60K35 Interacting random processes; statistical mechanics type mod; 60K50 Anomalous diffusion models (subdiffusion, superdiffusion, co; 82B41 Random walks, random surfaces, lattice animals, etc. in equi |
| 47 | 92 | Biology and other natural sciences | 60 | 5 | 11 | 60J70 Applications of Brownian motions and diffusion theory (popul; 60J85 Applications of branching processes; 60J95 Applications of coalescent processes |
| 48 | 80 | Classical thermodynamics, heat transfer | 92 | 5 | 12 | 80A30 Chemical kinetics in thermodynamics and heat transfer; 80A32 Chemically reacting flows; 80A50 Chemistry (general) in thermodynamics and heat transfer |
| 49 | 74 | Mechanics of deformable solids | 80 | 4 | 13 | 74Nxx Phase transformations in solids; 80A17 Thermodynamics of continua; 80A22 Stefan problems, phase changes, etc. |
| 50 | 90 | Operations research, mathematical programming | 49 | 17 | 8 | 49Mxx Numerical methods in optimal control; 90Cxx Mathematical programming; 49J27 Existence theories for problems in abstract spaces |
| 51 | 68 | Computer science | 90 | 10 | 9 | 68M10 Network design and communication in computer systems; 68M18 Wireless sensor networks as related to computer science; 68M20 Performance evaluation, queueing, and scheduling in the cont |
| 52 | 94 | Information and communication theory, circuits | 68 | 11 | 10 | 94Cxx Circuits, networks; 68P25 Data encryption (aspects in computer science); 68P30 Coding and information theory (compaction, compression, mode |
| 53 | 65 | Numerical analysis | 68 | 9 | 10 | 65Dxx Numerical approximation and computational geometry (primaril; 68Wxx Algorithms in computer science; 65D17 Computer-aided design (modeling of curves and surfaces) |
| 54 | 41 | Approximations and expansions | 65 | 4 | 11 | 41Axx Approximations and expansions; 65Dxx Numerical approximation and computational geometry (primaril; 41A05 Interpolation in approximation theory |
| 55 | 42 | Harmonic analysis on Euclidean spaces | 41 | 4 | 12 | 41Axx Approximations and expansions; 41A05 Interpolation in approximation theory; 41A10 Approximation by polynomials |
| 56 | 44 | Integral transforms, operational calculus | 42 | 4 | 13 | 44Axx Integral transforms, operational calculus; 44A05 General integral transforms; 44A60 Moment problems |
| 57 | 03 | Mathematical logic and foundations | 68 | 22 | 10 | 03B35 Mechanization of proofs and logical operations; 03B40 Combinatory logic and lambda calculus; 03B52 Fuzzy logic; logic of vagueness |
| 58 | 06 | Order, lattices, ordered algebraic structures | 03 | 16 | 11 | 06Bxx Lattices; 06Exx Boolean algebras (Boolean rings); 03D40 Word problems, etc. in computability and recursion theory |
| 59 | 08 | General algebraic systems | 03 | 7 | 11 | 08Axx Algebraic structures; 08Bxx Varieties; 03C05 Equational classes, universal algebra in model theory |
| 60 | 00 | General and overarching topics; collections | 03 | 2 | 11 | 00A30 Philosophy of mathematics; 03A05 Philosophical and critical aspects of logic and foundations |
| 61 | 01 | History and biography | 00 | 3 | 12 | 00A15 Bibliographies for mathematics in general; 00B60 Collections of reprinted articles; 01A75 Collected or selected works; reprintings or translations of  |
| 62 | 97 | Mathematics education | 01 | 3 | 13 | 97-03 History of mathematics education; 97A30 History in mathematics education; 97A40 Mathematics education and society |
