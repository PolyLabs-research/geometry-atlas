"""Read after the verdicts of docs/symmetry/oddities-predictions.md: commutators of the edge-kind Laplacians, and pairwise
   intersections of their eigenspaces inside the multiplicity spaces of the representations in the oddities.
Run: OMP_NUM_THREADS=2 uv run python scripts/oddities_pairs.py > data/symmetry/oddities_pairs.log
"""
import sys, numpy as np, scipy.linalg as sl, pyarrow.parquet as pq, itertools
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from oddities_data import ODD, build, laplacians, clusters
from oddities_followup import orbitals
gm = {r["group"]: r for r in pq.read_table(__import__("pathlib").Path(__file__).resolve().parent.parent / "data/coxeter/groups.parquet").to_pylist()}
rng = np.random.default_rng(5)
for sid, cons in ODD.items():
    sh = build(cons, gm); Ls = laplacians(sh); ks = list(Ls)
    for a, b in itertools.combinations(ks, 2):
        print(sid, cons, f"||[L{a+1},L{b+1}]|| = {np.linalg.norm(Ls[a] @ Ls[b] - Ls[b] @ Ls[a]):.3e}")
    # isotypic component of the target representation, as in oddities_followup
    n = sh["n"]; Lab = orbitals(sh); c = rng.normal(size=int(Lab.max()) + 1); C = c[Lab]; C = C + C.T
    vals, vecs = sl.eigh(C)
    words = [rng.integers(0, len(sh["gperm"]), size=rng.integers(3, 12)) for _ in range(6)]
    elems = []
    for w in words:
        p = np.arange(n)
        for s in w: p = sh["gperm"][s][p]
        elems.append(p)
    from collections import defaultdict
    reps = defaultdict(list)
    for a, b in clusters(vals, tol=1e-8):
        V = vecs[:, a:b]
        chi = tuple(round(float(np.trace(V.T @ V[np.argsort(g)])), 6) for g in elems)
        reps[(b - a, chi)].append(V)
    eig = {}
    for i, L in Ls.items():
        lv, lV = sl.eigh(L)
        eig[i] = {round(float(lv[a:b].mean()), 6): lV[:, a:b] for a, b in clusters(lv, tol=1e-8)}
    target = {"4d-0027": [(16, 4), (9, 5), (8, 4)], "6d-0079": [(81, 5)]}[sid]
    for (dim, chi), copies in reps.items():
        if (dim, len(copies)) not in target: continue
        U = np.concatenate(copies, axis=1); m = len(copies)
        def inter(B, E):
            _, sv, Wt = np.linalg.svd(E.T @ B, full_matrices=False); return B @ Wt[sv > 1 - 1e-8].T
        joint = {"4d-0027": (3.0, 6.0), "6d-0079": (0.0, 6.0, 5.0)}[sid]
        print(f"  rho {dim} x{m} ({chi[:2]}):")
        for (i, li), (j, lj) in itertools.combinations(list(zip(ks, joint)), 2):
            B = inter(inter(U, eig[i][li]), eig[j][lj])
            di = inter(U, eig[i][li]).shape[1] / dim; dj = inter(U, eig[j][lj]).shape[1] / dim
            print(f"     E{i+1}({li}) ∩ E{j+1}({lj}): {B.shape[1]/dim} (singles {di}, {dj}; forced {max(0, di + dj - m)})")
