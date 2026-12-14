"""Follow-up to the oddities (a read, run after the verdicts of docs/symmetry/oddities-predictions.md).

Hypothesis tested here: the joint eigenspaces of the edge-kind Laplacians are forced by counting inside multiplicity spaces.
Each kind-i Laplacian is a direct sum of copies of one face's Laplacian (the polytope of W_{J u {i}} ringed at i), with few
eigenvalues. For an irreducible representation rho occurring m times on the corners, the eigenspaces E_i(lambda) cut the
m-dimensional multiplicity space in subspaces of dimension d_i; k of them must meet in dimension >= d_1 + ... + d_k - (k-1) m.

For each shape: a generic element of the commutant of W (a random symmetric combination of the orbital matrices) splits the
corners' functions into single copies of irreducibles; characters at a few group elements sort the copies into
representations; then, for every representation, the d_i and the actual joint dimensions are compared with the bound.
Writes data/symmetry/oddities_followup.json.
Run: OMP_NUM_THREADS=2 uv run python scripts/oddities_followup.py
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import scipy.linalg as sl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from oddities_data import ODD, build, clusters, laplacians  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry/oddities_followup.json"


def orbitals(sh: dict) -> np.ndarray:
    """Lab[x, y] = index of the W_J-orbit of g_x^-1 y (orbital of the pair)."""
    n, gperm, J = sh["n"], sh["gperm"], sh["J"]
    lab = np.arange(n)

    def find(a):
        while lab[a] != a:
            lab[a] = lab[lab[a]]
            a = lab[a]
        return a

    for j in J:
        for a in range(n):
            ra, rb = find(a), find(int(gperm[j][a]))
            if ra != rb:
                lab[ra] = rb
    _, orb = np.unique([find(a) for a in range(n)], return_inverse=True)
    # g_x^-1 along the BFS tree of build(): rebuild it from the permutations
    inv = np.empty((n, n), dtype=np.int32)
    inv[0] = np.arange(n)
    seen = np.zeros(n, dtype=bool)
    seen[0] = True
    queue = [0]
    while queue:
        nxt = []
        for x in queue:
            for gp in gperm:
                y = int(gp[x])
                if not seen[y]:
                    seen[y] = True
                    inv[y] = inv[x][gp]          # g_y = s g_x, g_y^-1 = g_x^-1 s
                    nxt.append(y)
        queue = nxt
    return orb[inv]


def analyse(sid: str, cons: str, gm: dict, rng: np.random.Generator) -> dict:
    sh = build(cons, gm)
    n = sh["n"]
    Ls = laplacians(sh)
    kinds = list(Ls)
    Lab = orbitals(sh)
    r = int(Lab.max()) + 1
    c = rng.normal(size=r)
    C = c[Lab]
    C = C + C.T
    vals, vecs = sl.eigh(C)
    pieces = clusters(vals, tol=1e-8)
    # characters at a few random group elements (products of generators)
    words = [rng.integers(0, len(sh["gperm"]), size=rng.integers(3, 12)) for _ in range(6)]
    elems = []
    for w in words:
        p = np.arange(n)
        for s in w:
            p = sh["gperm"][s][p]
        elems.append(p)
    reps = defaultdict(list)
    for a, b in pieces:
        V = vecs[:, a:b]
        chi = tuple(round(float(np.trace(V.T @ V[np.argsort(g)])), 6) for g in elems)
        reps[(b - a, chi)].append(V)
    # eigen-decompositions of each kind
    eig = {}
    for i, L in Ls.items():
        lv, lV = sl.eigh(L)
        eig[i] = {round(float(lv[a:b].mean()), 6): lV[:, a:b] for a, b in clusters(lv, tol=1e-8)}
    out = {"construction": cons, "corners": n, "orbitals": r,
           "kind_spectra": {str(i + 1): sorted(eig[i]) for i in kinds}, "representations": []}
    for (dim, chi), copies in sorted(reps.items(), key=lambda kv: (-len(kv[1]), -kv[0][0])):
        m = len(copies)
        U = np.concatenate(copies, axis=1)                         # the isotypic component, dim * m columns
        rec = {"dim": dim, "multiplicity": m, "d": {}}
        sub = {}
        for i in kinds:
            for lam, E in eig[i].items():
                sv = np.linalg.svd(U.T @ E, compute_uv=False)              # cosines of the principal angles
                inter = int((sv > 1 - 1e-8).sum())                          # dim(E_i(lam) ∩ U)
                if inter > 0:
                    rec["d"][f"{i + 1}:{lam}"] = inter / dim
                    sub[(i, lam)] = E
        # joint dimensions for every choice of one eigenvalue per kind
        joints = []
        for choice in itertools.product(*[[lam for lam in eig[i]] for i in kinds]):
            ds = [rec["d"].get(f"{i + 1}:{lam}", 0) for i, lam in zip(kinds, choice)]
            if min(ds) == 0:
                continue
            bound = sum(ds) - (len(kinds) - 1) * m
            # actual: intersection of U with every E_i(lam)
            B = U
            for i, lam in zip(kinds, choice):
                E = eig[i][lam]
                if B.shape[1] == 0:
                    break
                _, sv, Wt = np.linalg.svd(E.T @ B, full_matrices=False)    # vectors of span(B) lying in span(E)
                B = B @ Wt[sv > 1 - 1e-8].T
            actual = B.shape[1] / dim
            if actual > 0 or bound > 0:
                joints.append({"eigenvalues": [float(x) for x in choice], "d": ds, "bound": bound, "actual": actual})
        rec["joints"] = joints
        out["representations"].append(rec)
    return out


def main() -> None:
    t0 = time.time()
    gm = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    rng = np.random.default_rng(5)
    res = {}
    for sid, cons in ODD.items():
        res[sid] = analyse(sid, cons, gm, rng)
        print(sid, cons, "orbitals", res[sid]["orbitals"], "kind spectra", res[sid]["kind_spectra"], f"[{time.time() - t0:.0f}s]")
        for rec in res[sid]["representations"]:
            js = [j for j in rec["joints"] if j["actual"] > 0]
            if rec["multiplicity"] >= 2 and js:
                print(f"  rho dim {rec['dim']} x{rec['multiplicity']}: d={rec['d']}")
                for j in js:
                    print(f"     joint {j['eigenvalues']} d={j['d']} bound={j['bound']} actual={j['actual']}")
    OUT.write_text(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
