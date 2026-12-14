"""Checks G1-G4 of docs/symmetry/rankd-predictions.md: the closed form of Izmestiev's per-corner totals for orbit polytopes of
rotation groups in every rank d >= 4,

    T_ij = 2^(d-1)/(d-2)! * prod_{k not in {i,j}} (a_k/b_k) / |det(s_1 p, ..., s_d p)|,

its corollary (explicit weights making the orbit polytope the slowest drawing), D4's plain weights, and the d = 3 control.
Floating point throughout (vertex-local Izmestiev matrices of scripts/izmestiev_high.py). Writes data/symmetry/rankd_checks.json.

    OMP_NUM_THREADS=1 uv run python scripts/rankd_checks.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import deque
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from scipy.spatial import ConvexHull, cKDTree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from izmestiev_high import local_izmestiev  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def coxeter(name):
    t, n = name[0], int(name[1:])
    M = np.full((n, n), 2)
    np.fill_diagonal(M, 1)
    def link(i, j, m):
        M[i, j] = M[j, i] = m
    if t in "ABF" or name in ("H3",):
        for i in range(n - 1):
            link(i, i + 1, 3)
        if t == "B":
            link(n - 2, n - 1, 4)
        if name == "F4":
            link(1, 2, 4)
        if name == "H3":
            link(0, 1, 5)
    elif t == "D":
        for i in range(n - 2):
            link(i, i + 1, 3)
        link(n - 3, n - 1, 3)
    elif name == "E6":       # 1-3-4-5-6 with 2 attached to 4 (Bourbaki), here 0-2-3-4-5 and 1-3
        for i, j in ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3)):
            link(i, j, 3)
    return M


def setup(name, build_orbit=True):
    M = coxeter(name)
    d = len(M)
    C = -np.cos(np.pi / M)
    np.fill_diagonal(C, 1.0)
    N = np.linalg.cholesky(C)                                   # rows: unit normals
    Om = np.linalg.inv(N).T                                     # rows: dual basis
    S = [np.eye(d) - 2 * np.outer(n, n) for n in N]
    pairs = list(itertools.combinations(range(d), 2))
    gens = {(i, j): S[i] @ S[j] for i, j in pairs}
    nu = {c: (1 if np.allclose(g @ g, np.eye(d)) else 2) for c, g in gens.items()}
    out = {"d": d, "M": M, "N": N, "Om": Om, "S": S, "pairs": pairs, "gens": gens, "nu": nu}
    if build_orbit:
        gl = []
        for g in gens.values():
            gl += [g, g.T]
        vg = np.sqrt(np.arange(2, d + 2, dtype=float))          # a generic vector: elements are told apart by w @ vg
        kfun = lambda w: tuple(np.rint((w @ vg) * 1e5).astype(np.int64))
        els, keys, q = [np.eye(d)], {kfun(np.eye(d)): 0}, deque([0])
        while q:
            w = q.popleft()
            for g in gl:
                x = els[w] @ g
                k = kfun(x)
                if k not in keys:
                    keys[k] = len(els)
                    els.append(x)
                    q.append(len(els) - 1)
        expected = {"A4": 60, "B4": 192, "D4": 96, "F4": 576, "A5": 360, "B5": 1920, "D5": 960, "A6": 2520, "B6": 23040,
                    "D6": 11520, "E6": 25920, "B3": 24, "H3": 60, "A3": 12}[name]
        assert len(els) == expected, (name, len(els), expected)
        out["els"] = np.array(els)
        out["keys"], out["kfun"] = keys, kfun
    return out


def formula(st, p):
    d, N, Om, S = st["d"], st["N"], st["Om"], st["S"]
    a, b = N @ p, Om @ p
    det = abs(float(np.linalg.det(np.array([s @ p for s in S]))))
    c = 2 ** (d - 1) / math.factorial(d - 2)
    return {(i, j): c * float(np.prod([a[k] / b[k] for k in range(d) if k not in (i, j)])) / det for (i, j) in st["pairs"]}, a, b


def local_totals(st, p, X=None):
    d = st["d"]
    if X is None:
        X = np.array([p] + [g @ p for g in st["gens"].values()] + [g.T @ p for c, g in st["gens"].items() if st["nu"][c] == 2])
        nb, lab = [], []
        k = 1
        for c in st["gens"]:
            nb.append(k); lab.append(c); k += 1
        for c in st["gens"]:
            if st["nu"][c] == 2:
                nb.append(k); lab.append(c); k += 1
    else:
        raise ValueError
    w, diag, bal, nf, pm = local_izmestiev(X, nb, 0)
    T = {}
    for wv, c in zip(w, lab):
        T[c] = T.get(c, 0.0) + float(wv)
    return T, bal, nf


def cone_extreme_ok(st, p, k=400):
    X = st["els"] @ p
    tree = cKDTree(X)
    i0 = int(tree.query(p)[1])
    dist, ids = tree.query(p, k=min(k, len(X)))
    ids = [int(i) for i in ids if int(i) != i0]
    U = X[ids] - p
    sc = U @ (-p)
    Z = U / sc[:, None]
    base = np.linalg.svd(Z - Z.mean(0))[2][: st["d"] - 1]
    hull = ConvexHull((Z - Z.mean(0)) @ base.T)
    ext = {ids[v] for v in hull.vertices}
    nbr = set()
    for c, g in st["gens"].items():
        for gg in ((g,) if st["nu"][c] == 1 else (g, g.T)):
            nbr.add(int(tree.query(gg @ p)[1]))
    return ext == nbr, len(ext), len(nbr)


def main():
    rng = np.random.default_rng(20261214)
    res = {"G1": {}, "G2": {}, "G3": {}, "G4": {}}
    # ---- G1
    worst, e_ok, f_ok = 0.0, True, True
    for name in ("A4", "B4", "D4", "F4", "A5", "B5", "D5", "A6", "B6", "D6", "E6"):
        st = setup(name)
        rows = []
        for _ in range(4):
            a0 = rng.uniform(0.4, 2.0, st["d"])
            p = np.linalg.solve(st["N"], a0)
            Tf, a, b = formula(st, p)
            To, bal, nf = local_totals(st, p)
            err = max(abs(To[c] - Tf[c]) / To[c] for c in st["pairs"])
            eok, next_, nnb = cone_extreme_ok(st, p)
            rows.append({"err": err, "balance": bal, "facets_at_corner": nf, "E_ok": eok, "extreme_rays": next_, "neighbours": nnb})
            worst = max(worst, err)
            e_ok &= eok
            f_ok &= nf == 2 * st["d"]
        res["G1"][name] = {"order": len(st["els"]), "worst_err": max(r["err"] for r in rows), "E_ok": all(r["E_ok"] for r in rows),
                           "facets_at_corner": sorted({r["facets_at_corner"] for r in rows})}
        log("G1", name, res["G1"][name])
    res["G1"]["held"] = bool(worst < 1e-8 and e_ok and f_ok)
    # ---- G2: weights c_ij = T_ij / nu_ij make the orbit polytope the slowest drawing
    g2 = True
    for name in ("A4", "B4", "F4", "A5", "D5"):
        st = setup(name)
        els, d = st["els"], st["d"]
        keys, kfun = st["keys"], st["kfun"]
        for _ in range(2):
            p = np.linalg.solve(st["N"], rng.uniform(0.4, 2.0, d))
            Tf, _, _ = formula(st, p)
            rows, cols, vals = [], [], []
            for c, g in st["gens"].items():
                wgt = Tf[c] / st["nu"][c]
                if st["nu"][c] == 1:
                    wgt = wgt / 2          # an involution's edge {w, wg} is reached from both ends
                for w in range(len(els)):
                    u = keys[kfun(els[w] @ g)]
                    rows += [w, u]; cols += [u, w]; vals += [wgt, wgt]
            W = sp.coo_matrix((vals, (rows, cols)), shape=(len(els), len(els))).tocsr()
            W.sum_duplicates()
            Lc = (sp.diags(np.asarray(W.sum(axis=1)).ravel()) - W).tocsc()
            ev = np.sort(spl.eigsh(Lc, k=d + 2, sigma=-1e-3 * float(np.abs(W).max()), which="LM", return_eigenvectors=False))
            X = els @ p
            lam = ev[1]
            mult = int(np.sum(np.abs(ev - lam) < 1e-8 * abs(lam)))
            resid = float(np.linalg.norm(Lc @ X - lam * X) / np.linalg.norm(lam * X))
            gap = float((ev[d + 1] - lam) / lam)
            ok = mult == d and resid < 1e-8 and gap > 0
            g2 &= ok
            res["G2"].setdefault(name, []).append({"mult": mult, "resid": resid, "gap": gap})
        log("G2", name, res["G2"][name])
    res["G2"]["held"] = bool(g2)
    # ---- G3: D4's theta_2-drawing has equal per-edge Izmestiev entries
    st = setup("D4")
    Tm = sum((g if st["nu"][c] == 1 else g + g.T) for c, g in st["gens"].items())
    ev, V = np.linalg.eigh((Tm + Tm.T) / 2)
    p = V[:, np.argmax(ev)]
    if (st["N"] @ p).sum() < 0:
        p = -p
    Tf, a, b = formula(st, p)
    wper = [Tf[c] / st["nu"][c] for c in st["pairs"]]
    To, _, _ = local_totals(st, p)
    wloc = [To[c] / st["nu"][c] for c in st["pairs"]]
    spread = float(np.ptp(wloc) / np.mean(wloc))
    res["G3"] = {"per_edge_entries_formula": wper, "per_edge_entries_local": wloc, "relative_spread": spread,
                 "in_open_chamber": bool(np.all(st["N"] @ p > 0)), "held": bool(spread < 1e-9 and np.all(st["N"] @ p > 0))}
    log("G3", {k: v for k, v in res["G3"].items() if k != "per_edge_entries_formula"})
    # ---- G4: d = 3 control
    g4 = True
    for name in ("B3", "H3"):
        st = setup(name, build_orbit=False)
        for _ in range(3):
            p = np.linalg.solve(st["N"], rng.uniform(0.4, 2.0, 3))
            Tf, _, _ = formula(st, p)
            To, _, _ = local_totals(st, p)
            for c in st["pairs"]:
                err = abs(To[c] - Tf[c]) / To[c]
                m = int(st["M"][c])
                ok = err < 1e-8 if m >= 3 else err > 0.05
                g4 &= ok
                res["G4"].setdefault(name, []).append({"pair": f"{c[0] + 1}{c[1] + 1}", "m": m, "err": err, "as_predicted": ok})
        log("G4", name, [(r["pair"], r["m"], round(r["err"], 3)) for r in res["G4"][name][:3]])
    res["G4"]["held"] = bool(g4)
    res["seconds"] = round(time.time() - T0, 1)
    json.dump(res, open(OUT / "rankd_checks.json", "w"), indent=1, default=str)
    for k in ("G1", "G2", "G3", "G4"):
        print(k, "HELD" if res[k]["held"] else "FAILED")


if __name__ == "__main__":
    main()
