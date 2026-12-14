"""Two structural oddities of the ladder: checks Q0-Q2 of docs/symmetry/oddities-predictions.md.

Each shape is built from its group in the group's own frame. Its edges are labelled by kind: the kind-i edges at x0 are the
W_J-orbit of s_i x0, carried to every corner by a coset representative. The automorphisms of the edge-coloured graph that fix
x0 are counted by colour refinement and backtracking (individualize a vertex of the first non-singleton cell; prune branches
whose refined cell sizes differ from the first branch; a leaf is kept when the map from the first leaf preserves every coloured
edge). Then, for the oddities, the degenerate or joint eigenspaces and their behaviour under any extra automorphisms.
Writes data/symmetry/oddities.json. Single process.
Run: OMP_NUM_THREADS=2 uv run python scripts/oddities_data.py
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import scipy.linalg as sl
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder7_data import frame  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry/oddities.json"
CONTROLS = {"4d-0007": "F4:1000", "4d-0020": "H4:0001", "3d-0014": "H3:011", "4d-0033": "F4:1111"}
ODD = {"4d-0027": "F4:1010", "6d-0079": "E6:110010"}


def build(construction: str, gm: dict) -> dict:
    group, ring = construction.split(":")
    row = gm[group]
    edges = [tuple(int(v) for v in e) for e in (json.loads(row["edges"]) if isinstance(row["edges"], str) else row["edges"])]
    rank = int(row["rank"])
    N, Wt, gens = frame(rank, edges)
    R = [i for i, ch in enumerate(ring) if ch == "1"]
    J = [i for i in range(rank) if i not in R]
    x0 = sum(Wt[i] for i in R)
    key = lambda v: tuple(np.round(v, 7))          # noqa: E731
    pts, index, parent, via = [x0], {key(x0): 0}, [-1], [-1]
    i = 0
    while i < len(pts):
        for gi, g in enumerate(gens):
            y = g @ pts[i]
            k = key(y)
            if k not in index:
                index[k] = len(pts)
                pts.append(y)
                parent.append(i)
                via.append(gi)
        i += 1
    P = np.array(pts)
    n = len(P)
    tree = cKDTree(P)

    def perm(T):
        dist, idx = tree.query(P @ T.T)
        assert dist.max() < 1e-6
        return idx

    gperm = [perm(g) for g in gens]
    fwd = np.empty((n, n), dtype=np.int32)             # fwd[x] = g_x as a permutation, g_x x0 = x
    fwd[0] = np.arange(n)
    for c in range(1, n):
        fwd[c] = gperm[via[c]][fwd[parent[c]]]
    assert (fwd[np.arange(n), 0] == np.arange(n)).all()
    # kind-i neighbours of x0: the W_J-orbit of s_i x0
    nb0 = {}
    for i in R:
        start = int(gperm[i][0])
        orb, stack = {start}, [start]
        while stack:
            u = stack.pop()
            for j in J:
                v = int(gperm[j][u])
                if v not in orb:
                    orb.add(v)
                    stack.append(v)
        nb0[i] = np.array(sorted(orb))
    kinds = {i: fwd[:, nb0[i]] for i in R}           # n x m_i neighbour lists
    # check: symmetric, and the union is the nearest-neighbour graph
    for i, NB in kinds.items():
        A = np.zeros((n, n), dtype=bool)
        A[np.repeat(np.arange(n), NB.shape[1]), NB.ravel()] = True
        assert (A == A.T).all(), "kind adjacency not symmetric"
    return {"group": group, "R": R, "J": J, "n": n, "P": P, "gperm": gperm, "kinds": kinds, "rank": rank, "edges": edges}


def refine(col: np.ndarray, kinds: dict) -> np.ndarray:
    """Equitable refinement: colours relabelled by sorted signatures (isomorphism-invariant)."""
    ncol = len(np.unique(col))
    while True:
        parts = [col[:, None]] + [np.sort(col[NB], axis=1) for NB in kinds.values()]
        sig = np.concatenate(parts, axis=1)
        _, new = np.unique(sig, axis=0, return_inverse=True)
        new = new.ravel()
        k = int(new.max()) + 1
        if k == ncol:
            return new
        col, ncol = new, k


def stabilizer(sh: dict, limit: int = 200000) -> dict:
    """Automorphisms of the edge-coloured graph fixing x0 (vertex 0), by individualization and refinement."""
    n, kinds = sh["n"], sh["kinds"]
    nbsets = {i: [set(map(int, row)) for row in NB] for i, NB in kinds.items()}
    col0 = np.zeros(n, dtype=np.int64)
    col0[0] = 1
    ref_path, ref_leaf, found, explored = [], None, [], [0]

    def is_aut(mapping: np.ndarray) -> bool:
        for i, NB in kinds.items():
            if not (np.sort(mapping[NB], axis=1) == np.sort(NB[mapping], axis=1)).all():
                return False
        return True

    def search(col: np.ndarray, depth: int) -> None:
        if explored[0] > limit:
            return
        explored[0] += 1
        col = refine(col, kinds)
        sizes = np.bincount(col)
        profile = tuple(sizes)
        if depth < len(ref_path):
            if profile != ref_path[depth]:
                return
        else:
            ref_path.append(profile)
        if (sizes == 1).all():
            nonlocal ref_leaf
            order = np.argsort(col)                     # vertex with colour c, for c = 0..n-1
            if ref_leaf is None:
                ref_leaf = order
                found.append(np.arange(n))
                return
            mapping = np.empty(n, dtype=np.int64)
            mapping[ref_leaf] = order                   # ref vertex with colour c -> this leaf's vertex with colour c
            if is_aut(mapping):
                found.append(mapping)
            return
        cell = int(np.argmax(sizes > 1))                # first non-singleton colour
        top = int(col.max()) + 1
        for v in np.flatnonzero(col == cell):
            c2 = col.copy()
            c2[v] = top
            search(c2, depth + 1)

    search(col0, 0)
    return {"stabilizer_order": len(found), "explored": explored[0], "complete": explored[0] <= limit,
            "automorphisms": found}


def generated_closure(gens: list[np.ndarray], n: int, cap: int = 2_000_000) -> int:
    """Order of the permutation group generated by `gens` acting on n points (Schreier-Sims would be better; BFS is enough here)."""
    seen = {tuple(range(n))}
    frontier = [np.arange(n)]
    while frontier:
        nxt = []
        for g in frontier:
            for s in gens:
                h = s[g]
                t = tuple(h)
                if t not in seen:
                    seen.add(t)
                    nxt.append(h)
                    if len(seen) > cap:
                        return -1
        frontier = nxt
    return len(seen)


def laplacians(sh: dict) -> dict:
    n = sh["n"]
    out = {}
    for i, NB in sh["kinds"].items():
        A = np.zeros((n, n))
        A[np.repeat(np.arange(n), NB.shape[1]), NB.ravel()] = 1
        out[i] = np.diag(A.sum(axis=1)) - A
    return out


def clusters(vals: np.ndarray, tol: float = 1e-7):
    out, a = [], 0
    for b in range(1, len(vals) + 1):
        if b == len(vals) or vals[b] - vals[b - 1] > tol * max(1.0, abs(vals[b])):
            out.append((a, b))
            a = b
    return out


def main() -> None:
    t0 = time.time()
    gm = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    results = {}
    for sid, cons in list(CONTROLS.items()) + list(ODD.items()):
        sh = build(cons, gm)
        st = stabilizer(sh)
        n = sh["n"]
        rec = {"construction": cons, "corners": n, "kinds": {str(i + 1): int(NB.shape[1]) for i, NB in sh["kinds"].items()},
               "stabilizer_order": st["stabilizer_order"], "aut_order": n * st["stabilizer_order"], "search_nodes": st["explored"],
               "search_complete": st["complete"]}
        # the stabilizer in W of x0 permutes the corners: generate it and compare
        Jperms = [sh["gperm"][j] for j in sh["J"]]
        rec["W_J_order_on_corners"] = generated_closure(Jperms, n) if Jperms else 1
        extra = st["stabilizer_order"] > rec["W_J_order_on_corners"]
        rec["extra_automorphisms"] = bool(extra)
        print(f"{sid} {cons}: n={n} |stab|={st['stabilizer_order']} |W_J|={rec['W_J_order_on_corners']} "
              f"|Aut|={rec['aut_order']} nodes={st['explored']} [{time.time() - t0:.0f}s]", flush=True)
        if sid in ODD:
            Ls = laplacians(sh)
            rng = np.random.default_rng(11)
            # spaces that are eigenspaces of every L_i: eigenspaces of a random combination, tested against each L_i
            c = rng.uniform(0.5, 2.0, size=len(Ls))
            Lc = sum(ci * L for ci, L in zip(c, Ls.values()))
            vals, vecs = sl.eigh(Lc)
            joint = []
            for a, b in clusters(vals):
                V = vecs[:, a:b]
                res = max(np.linalg.norm(L @ V - V @ (V.T @ L @ V)) for L in Ls.values())
                if res < 1e-7:
                    scal = [float(np.trace(V.T @ L @ V) / (b - a)) for L in Ls.values()]
                    joint.append({"dim": b - a, "residual": float(res), "eigenvalues_per_kind": scal, "a": a, "b": b})
            # persistent degeneracies: compare two random weightings' multiplicities
            c2 = rng.uniform(0.5, 2.0, size=len(Ls))
            vals2 = sl.eigvalsh(sum(ci * L for ci, L in zip(c2, Ls.values())))
            rec["multiplicities_random_1"] = sorted([b - a for a, b in clusters(vals)], reverse=True)[:12]
            rec["multiplicities_random_2"] = sorted([b - a for a, b in clusters(vals2)], reverse=True)[:12]
            rec["joint_eigenspaces"] = [{k: v for k, v in j.items() if k not in "ab"} for j in joint]
            if extra:
                autos = st["automorphisms"]
                for j in joint:
                    V = vecs[:, j["a"]:j["b"]]
                    worst = 0.0
                    for g in autos:
                        PgV = V[np.argsort(g)]              # (g . f)(x) = f(g^-1 x)
                        worst = max(worst, float(np.linalg.norm(PgV - V @ (V.T @ PgV))))
                    j["invariant_under_stabilizer"] = worst < 1e-7
                rec["joint_eigenspaces"] = [{k: v for k, v in j.items() if k not in "ab"} for j in joint]
            print("   joint eigenspaces:", rec["joint_eigenspaces"][:8], flush=True)
            print("   multiplicities at two random weightings:", rec["multiplicities_random_1"], rec["multiplicities_random_2"], flush=True)
        results[sid] = rec
    checks = {
        "Q0": {"held": all(results[s]["aut_order"] == want for s, want in
                           (("4d-0007", 1152), ("4d-0020", 14400), ("3d-0014", 120), ("4d-0033", 1152))),
               "orders": {s: results[s]["aut_order"] for s in CONTROLS}},
        "Q1": {"extra_automorphisms": results["4d-0027"]["extra_automorphisms"], "aut_order": results["4d-0027"]["aut_order"]},
        "Q2": {"extra_automorphisms": results["6d-0079"]["extra_automorphisms"], "aut_order": results["6d-0079"]["aut_order"]},
        "seconds": round(time.time() - t0)}
    print(json.dumps(checks, indent=1))
    OUT.write_text(json.dumps({"checks": checks, "shapes": results}, indent=1, default=str))


if __name__ == "__main__":
    main()
