"""Checks F1-F4 of docs/symmetry/factor2-predictions.md: the closed form of Izmestiev's per-corner totals for free orbit
polytopes of rotation groups in rank 4,

    T_ij = 4 a_k a_l / (b_k b_l |det(s_1 p, ..., s_4 p)|),   {k, l} = [4] - {i, j},

with a_i = <p, n_i> (unit normals) and b_i = <p, omega_i> (dual basis), and why it gives the exact factor 2.

F1: floating point, 20 random chamber points each for A4, B4, F4, D4 (formula against the all-facets Izmestiev matrix; cells
around each edge type). F2: exact, at the theta_2-drawings of A4+, B4+, F4+ (ratios of the squared totals against the formula,
in the number field of scripts/certify_orbits.py). F3: exact flip symmetry at p*. F4: the reciprocal rule fails.
Writes data/symmetry/factor2_checks.json.

    OMP_NUM_THREADS=1 uv run python scripts/factor2_checks.py
"""
from __future__ import annotations

import io
import itertools
import json
import contextlib
import sys
import time
from collections import deque
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import certify_orbits as co  # noqa: E402
from beyond_data import facet_data, izmestiev  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()
PAIRS = list(itertools.combinations(range(4), 2))


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def comp(i, j):
    return [m for m in range(4) if m not in (i, j)]


# ------------------------------------------------------------------ F1, F4: floating point
def float_setup(name):
    S, seed = co.group_data(name)
    Sf = [np.array([[float(c) for c in r] for r in M]) for M in S]
    # Euclidean coordinates: the invariant metric of the whole group
    els_full, keys, q = [np.eye(4)], {tuple(np.round(np.eye(4), 9).ravel())}, deque([0])
    while q:
        w = q.popleft()
        for s in Sf:
            x = els_full[w] @ s
            k = tuple(np.round(x, 9).ravel())
            if k not in keys:
                keys.add(k)
                els_full.append(x)
                q.append(len(els_full) - 1)
    Gm = sum(e.T @ e for e in els_full) / len(els_full)
    L = np.linalg.cholesky(Gm)
    Tm, Ti = L.T, np.linalg.inv(L.T)
    SE = [Tm @ s @ Ti for s in Sf]
    seedE = Tm @ np.array([float(c) for c in seed])
    N = []
    for s in SE:
        ev, V = np.linalg.eigh((s + s.T) / 2)
        n = V[:, np.argmin(ev)]
        N.append(n if n @ seedE > 0 else -n)
    N = np.array(N)
    gens = [(i, j, SE[i] @ SE[j]) for i, j in PAIRS]
    els, keys, q = [np.eye(4)], {tuple(np.round(np.eye(4), 9).ravel())}, deque([0])
    while q:
        w = q.popleft()
        for _, _, g in gens:
            for gg in (g, g.T):
                x = els[w] @ gg
                k = tuple(np.round(x, 9).ravel())
                if k not in keys:
                    keys.add(k)
                    els.append(x)
                    q.append(len(els) - 1)
    idx = {tuple(np.round(e, 9).ravel()): i for i, e in enumerate(els)}
    edges, cls = {}, {}
    for (i, j, g) in gens:
        for w in range(len(els)):
            u = idx[tuple(np.round(els[w] @ g, 9).ravel())]
            e = (min(w, u), max(w, u))
            edges.setdefault(e, (i, j))
    E = np.array(sorted(edges))
    cls = [edges[tuple(e)] for e in E]
    nu = {(i, j): (1 if np.allclose(g @ g, np.eye(4)) else 2) for i, j, g in gens}
    m_ij = {(i, j): next(m for m in range(1, 13) if np.allclose(np.linalg.matrix_power(g, m), np.eye(4))) for i, j, g in gens}
    return {"SE": SE, "N": N, "Om": np.linalg.inv(N).T, "gens": gens, "els": els, "idx": idx, "E": E, "cls": cls, "nu": nu, "m": m_ij}


def float_point(st, a):
    N, Om, SE, els, E, cls, gens = st["N"], st["Om"], st["SE"], st["els"], st["E"], st["cls"], st["gens"]
    p = np.linalg.solve(N, a)
    X = np.array([e @ p for e in els])
    z = izmestiev(X, E)
    Tobs = {}
    for (i, j, g) in gens:
        w = z["w"][[k for k, c in enumerate(cls) if c == (i, j)]]
        Tobs[(i, j)] = float(w.mean()) * st["nu"][(i, j)]
    b = Om @ p
    sp = np.array([p - 2 * (p @ n) * n for n in N])
    det = abs(float(np.linalg.det(sp)))
    Tpred = {(i, j): 4 * a[k] * a[l] / (b[k] * b[l] * det) for (i, j) in PAIRS for k, l in [comp(i, j)]}
    err = max(abs(Tobs[c] - Tpred[c]) / Tobs[c] for c in PAIRS)
    rec = {(i, j): a[i] * a[j] / (b[i] * b[j]) for (i, j) in PAIRS}
    cst = np.exp(np.mean([np.log(Tobs[c] / rec[c]) for c in PAIRS]))
    rec_err = max(abs(Tobs[c] - cst * rec[c]) / Tobs[c] for c in PAIRS)
    # cells around each edge type at the identity
    normals, offsets, members = facet_data(X)
    cells_ok = True
    tree = cKDTree(X)
    # tetrahedra at the identity vertex: s_m (s_1 p, ..., s_4 p) in the even orbit
    tets = set()
    for mm in range(4):
        dist, ids = tree.query(np.array([SE[mm] @ sp[n] for n in range(4)]))
        assert dist.max() < 1e-9 * np.abs(X).max()
        tets.add(frozenset(int(i_) for i_ in ids))
    detail = {}
    for (i, j, g) in gens:
        u = 0
        v = st["idx"][tuple(np.round(g, 9).ravel())]
        around = [f for f, mem in enumerate(members) if u in mem and v in mem]
        big, tet, other = [], [], []
        for f in around:
            nrm = normals[f]
            par = [k for k in range(4) if abs(abs(nrm @ Om[k]) / np.linalg.norm(Om[k]) - 1) < 1e-9]
            if par:
                big.append(par[0])
            elif frozenset(int(x) for x in members[f]) in tets:
                tet.append(f)
            else:
                other.append(f)
        k, l = comp(i, j)
        expect_t = 1 if st["m"][(i, j)] >= 3 else 2
        ok = sorted(big) == [k, l] and len(tet) == expect_t and not other
        cells_ok &= ok
        detail[f"{i + 1}{j + 1}"] = {"big_cells_opposite": [x + 1 for x in sorted(big)], "tetrahedra": len(tet), "other": len(other)}
    return err, rec_err, cells_ok, detail


# ------------------------------------------------------------------ F2, F3: exact
def exact_checks(name, stash):
    d = stash[name]
    K, p, els, S, per_pair = d["K"], d["p"], d["els"], d["S"], d["per_pair"]
    Q = co.NF([0, 1])
    G = [[sum((w[r][i] * w[r][j] for w in els for r in range(4)), Fr(0)) for j in range(4)] for i in range(4)]
    alphas = []
    for s in S:
        M = [[Q.emb(s[i][j] + (1 if i == j else 0)) for j in range(4)] for i in range(4)]
        v = Q.nullvec(M)
        alphas.append([c[0] for c in v])
    Ga = [[sum(G[i][k] * al[k] for k in range(4)) for i in range(4)] for al in alphas]       # G alpha_i
    A = [[Ga[j][k] for k in range(4)] for j in range(4)]                                       # rows alpha_j^T G
    varpi = [co.solve_q(A, [Fr(1) if r == i else Fr(0) for r in range(4)]) for i in range(4)]
    Gv = [[sum(G[r][k] * vv[k] for k in range(4)) for r in range(4)] for vv in varpi]
    def pdot(vec):                                    # p^T vec, p over K, vec rational
        acc = K.Z
        for c, q in zip(p, vec):
            acc = K.add(acc, K.scal(c, q))
        return acc
    aa = [sum(alphas[i][k] * Ga[i][k] for k in range(4)) for i in range(4)]                  # |alpha_i|^2
    pa = [pdot(Ga[i]) for i in range(4)]                                                       # <p, alpha_i>
    pv = [pdot(Gv[i]) for i in range(4)]                                                       # <p, varpi_i>
    x = [K.mul(K.scal(pv[i], aa[i]), K.inv(pa[i])) for i in range(4)]                         # b_i / a_i
    T2 = {}
    for (i, j) in PAIRS:
        w2 = per_pair[f"{i + 1}{j + 1}"]
        g = co.mmul(S[i], S[j])
        nu = 1 if co.mmul(g, g) == co.I4 else 2
        T2[(i, j)] = K.scal(w2, Fr(nu * nu))
    ok = True
    xx = {c: K.mul(x[c[0]], x[c[1]]) for c in PAIRS}
    for c in PAIRS:
        lhs = K.mul(T2[c], K.mul(xx[(0, 1)], xx[(0, 1)]))
        rhs = K.mul(T2[(0, 1)], K.mul(xx[c], xx[c]))
        ok &= K.zero(K.sub(lhs, rhs))
    a2 = [K.mul(K.mul(pa[i], pa[i]), K.inv(K.emb(aa[i]))) for i in range(4)]
    b2 = [K.scal(K.mul(pv[i], pv[i]), aa[i]) for i in range(4)]
    flip = {"a1=a4": K.zero(K.sub(a2[0], a2[3])), "a2=a3": K.zero(K.sub(a2[1], a2[2])),
            "b1=b4": K.zero(K.sub(b2[0], b2[3])), "b2=b3": K.zero(K.sub(b2[1], b2[2]))}
    xr = [float(K.dec(K.mul(x[i], K.inv(x[0])))) for i in range(4)]
    return ok, flip, xr


def main():
    res = {"F1": {}, "F4": {}}
    rng = np.random.default_rng(20261213)
    worst, worst_rec_min, cells_all = 0.0, 1e9, True
    for name in ("A4", "B4", "F4", "D4"):
        st = float_setup(name)
        rows = []
        for t in range(20):
            a = rng.uniform(0.3, 2.0, 4)
            err, rec_err, cells_ok, detail = float_point(st, a)
            rows.append({"a": a.tolist(), "formula_rel_err": err, "reciprocal_rule_err": rec_err, "cells_ok": cells_ok})
            worst = max(worst, err)
            worst_rec_min = min(worst_rec_min, rec_err)
            cells_all &= cells_ok
            if t == 0:
                res["F1"][f"{name}_cells_at_first_point"] = detail
        res["F1"][name] = {"points": len(rows), "worst_rel_err": max(r["formula_rel_err"] for r in rows),
                           "cells_ok": all(r["cells_ok"] for r in rows),
                           "smallest_reciprocal_rule_err": min(r["reciprocal_rule_err"] for r in rows)}
        log(name, res["F1"][name])
    res["F1"]["held"] = bool(worst < 1e-8 and cells_all)
    res["F4"] = {"smallest_reciprocal_rule_err_over_all_points": worst_rec_min, "held": bool(worst_rec_min > 0.05)}
    stash, dummy = {}, {}
    with contextlib.redirect_stdout(io.StringIO()):
        for name in ("A4", "B4", "F4"):
            co.run(name, dummy, stash)
    res["F2"], res["F3"] = {}, {}
    for name in ("A4", "B4", "F4"):
        ok, flip, xr = exact_checks(name, stash)
        res["F2"][name] = {"formula_exact_on_all_6_types": ok, "x_over_x1": xr}
        res["F3"][name] = flip
        log(name, "F2", ok, "F3", flip, "x/x1", [round(v, 6) for v in xr])
    res["F2"]["held"] = all(res["F2"][n]["formula_exact_on_all_6_types"] for n in ("A4", "B4", "F4"))
    res["F3"]["held"] = bool(all(all(res["F3"][n].values()) for n in ("A4", "F4")) and not all(res["F3"]["B4"].values()))
    res["seconds"] = round(time.time() - T0, 1)
    json.dump(res, open(OUT / "factor2_checks.json", "w"), indent=1, default=str)
    for k in ("F1", "F2", "F3", "F4"):
        print(k, "HELD" if res[k]["held"] else "FAILED")


if __name__ == "__main__":
    main()
