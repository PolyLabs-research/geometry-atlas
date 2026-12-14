"""Checks P1-P3 of docs/symmetry/structure-predictions.md: the face structure of generic rotation-orbit polytopes.

P1 (exact): the key inequality <p - w p, v> >= 2 over all of W, equality exactly at the simple reflections (rational points;
    roots with rational squared lengths, so everything is rational).
P2 (floating point, a scan including points near the walls): edges at p = r_ij^(+-1) p; facets through p = the simplices
    Delta_m (normal s_m v) and the cells C_k (normal omega_k); their number.
P3 (floating point): Proposition 6.3's formula against vertex-local Izmestiev totals at near-wall points.
Writes data/symmetry/structure_checks.json.

    OMP_NUM_THREADS=1 uv run python scripts/structure_checks.py
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import deque
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import rankd_checks as rk  # noqa: E402
from beyond_data import facet_data  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


# ------------------------------------------------------------------ P1: exact key inequality
ROOTS = {
    "B3": [(1, -1, 0), (0, 1, -1), (0, 0, 1)],
    "A4": [(1, -1, 0, 0, 0), (0, 1, -1, 0, 0), (0, 0, 1, -1, 0), (0, 0, 0, 1, -1)],
    "B4": [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1)],
    "D4": [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)],
    "F4": [(0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1), (Fr(1, 2), Fr(-1, 2), Fr(-1, 2), Fr(-1, 2))],
    "B5": [(1, -1, 0, 0, 0), (0, 1, -1, 0, 0), (0, 0, 1, -1, 0), (0, 0, 0, 1, -1), (0, 0, 0, 0, 1)],
}


def exact_p1(name, rng):
    al = [tuple(Fr(x) for x in a) for a in ROOTS[name]]
    D = len(al[0])
    d = len(al)
    dot = lambda u, v: sum(x * y for x, y in zip(u, v))
    refl = lambda a: (lambda x: tuple(xi - 2 * dot(x, a) / dot(a, a) * ai for xi, ai in zip(x, a)))
    S = [refl(a) for a in al]
    # the group as permutations of a generic point's orbit: closure on images of a rational point
    # (elements are identified with images of the probe, which has trivial stabilizer)
    probe = tuple(Fr(k * k + 3 * k + 7, 11) for k in range(D))
    if name == "A4":
        mean = sum(probe) / D
        probe = tuple(x - mean for x in probe)
    words = {probe: ()}
    q = deque([probe])
    while q:
        x = q.popleft()
        for i, s in enumerate(S):
            y = s(x)
            if y not in words:
                words[y] = words[x] + (i,)
                q.append(y)
    order = len(words)
    ok_all, rows = True, []
    for _ in range(3):
        # a rational point in the open chamber: solve <p, alpha_k> = c_k > 0 (least norm, in the span of the roots)
        c = [Fr(int(x), 7) for x in rng.integers(2, 40, d)]
        G = [[dot(al[i], al[j]) for j in range(d)] for i in range(d)]
        coef = solve(G, c)                                   # p = sum coef_j alpha_j
        p = tuple(sum(coef[j] * al[j][t] for j in range(d)) for t in range(D))
        # v = sum_k |alpha_k|^2 varpi_k / <p, alpha_k>, with varpi dual to alpha inside span(alpha): varpi_k = sum (G^-1)_kj alpha_j
        Ginv = [solve(G, [Fr(1) if r == k else Fr(0) for r in range(d)]) for k in range(d)]
        varpi = [tuple(sum(Ginv[k][j] * al[j][t] for j in range(d)) for t in range(D)) for k in range(d)]
        v = tuple(sum(dot(al[k], al[k]) * varpi[k][t] / dot(p, al[k]) for k in range(d)) for t in range(D))
        eq, worst_ok = [], True
        for x, w in words.items():
            if not w:
                continue
            # apply the same word to p
            y = p
            for i in reversed(w):
                y = S[i](y)
            val = dot(tuple(a - b for a, b in zip(p, y)), v)
            if val < 2:
                worst_ok = False
            if val == 2:
                eq.append(w)
        simple_eq = sorted(eq) == sorted([(i,) for i in range(d)])
        ok_all &= worst_ok and simple_eq
        rows.append({"ge_2_everywhere": worst_ok, "equality_exactly_at_simple_reflections": simple_eq, "equalities": len(eq)})
    return order, ok_all, rows


def solve(M, b):
    n = len(M)
    A = [list(M[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        r = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[r] = A[r], A[c]
        piv = A[c][c]
        A[c] = [x / piv for x in A[c]]
        for r2 in range(n):
            if r2 != c and A[r2][c] != 0:
                f = A[r2][c]
                A[r2] = [x - f * y for x, y in zip(A[r2], A[c])]
    return [A[i][n] for i in range(n)]


# ------------------------------------------------------------------ P2: scan
def in_cone(D, target):
    """Is target a nonnegative combination of the rows of D? (LP feasibility, HiGHS)"""
    res = linprog(np.zeros(len(D)), A_eq=D.T, b_eq=target, bounds=[(0, None)] * len(D), method="highs")
    return res.status == 0


def scan_point(st, a):
    """Amendment 1: edges by LP on unit directions; facets through p from the cone of the extreme directions."""
    d, N, Om, S = st["d"], st["N"], st["Om"], st["S"]
    p = np.linalg.solve(N, a)
    X = st["els"] @ p
    i0 = int(np.argmin(np.linalg.norm(X - p, axis=1)))
    keys, kfun = st["keys"], st["kfun"]
    nbr = []
    for c, g in st["gens"].items():
        for gg in ((g,) if st["nu"][c] == 1 else (g, g.T)):
            nbr.append(keys[kfun(gg)])
    nbr = sorted(set(nbr))
    U = X - p
    Du = np.zeros_like(U)
    nz = np.arange(len(X)) != i0
    Du[nz] = U[nz] / np.linalg.norm(U[nz], axis=1)[:, None]
    # each expected neighbour is extreme (not in the cone of all other directions) ...
    others_all = [i for i in range(len(X)) if i != i0]
    nbr_extreme = all(not in_cone(Du[[i for i in others_all if i != k]], Du[k]) for k in nbr)
    # ... and every other direction lies in the cone of the expected neighbours
    Dn = Du[nbr]
    rest_inside = all(in_cone(Dn, Du[i]) for i in others_all if i not in set(nbr))
    e_ok = nbr_extreme and rest_inside
    # facets through p: the cone of the extreme directions, via the hull of {0} and those unit vectors
    pts = np.vstack([np.zeros(d), Dn])
    hull = ConvexHull(pts)
    eqs = hull.equations
    through0 = eqs[np.abs(eqs[:, -1]) < 1e-9, :-1]
    through0 /= np.linalg.norm(through0, axis=1)[:, None]
    uniq = []
    for nrm in through0:
        if not any(np.linalg.norm(nrm - u) < 1e-7 for u in uniq):
            uniq.append(nrm)
    a_ = N @ p
    v = (Om / a_[:, None]).sum(0)
    cand = [w / np.linalg.norm(w) for w in Om] + [(s @ v) / np.linalg.norm(s @ v) for s in S]
    kinds = []
    for nrm in uniq:
        hit = [k for k, cv in enumerate(cand) if abs(nrm @ cv - 1) < 1e-7]
        kinds.append(hit[0] if hit else None)
    M = st["M"]
    expected = 2 * d if d >= 4 else 3 + sum(1 for i, j in itertools.combinations(range(3), 2) if M[i, j] >= 3)
    f_ok = len(uniq) == expected and None not in kinds and len(set(kinds)) == len(kinds)
    return e_ok, f_ok, len(uniq)


def main():
    rng = np.random.default_rng(20261214)
    res = {"P1": {}, "P2": {}, "P3": {}}
    ok1 = True
    for name in ROOTS:
        order, ok, rows = exact_p1(name, rng)
        res["P1"][name] = {"order_W": order, "rows": rows}
        ok1 &= ok
        log("P1", name, order, ok, rows)
    res["P1"]["held"] = bool(ok1)
    ok2 = True
    for name in ("A3", "B3", "H3", "A4", "B4", "D4", "F4", "A5", "B5", "D5"):
        st = rk.setup(name)
        d = st["d"]
        stats = {"inside": [0, 0], "one_small": [0, 0], "two_small": [0, 0]}
        for kind in stats:
            for _ in range(10):
                a = rng.uniform(0.5, 2.0, d)
                if kind != "inside":
                    idx = rng.choice(d, size=1 if kind == "one_small" else 2, replace=False)
                    a[idx] = a[idx] * 1e-3
                e_ok, f_ok, nf = scan_point(st, a)
                stats[kind][0] += int(e_ok)
                stats[kind][1] += int(f_ok)
                ok2 &= e_ok and f_ok
        res["P2"][name] = {k: {"edges_ok": v[0], "facets_ok": v[1], "of": 10} for k, v in stats.items()}
        log("P2", name, res["P2"][name])
    res["P2"]["held"] = bool(ok2)
    ok3, worst3 = True, 0.0
    for name in ("A4", "B4", "D4", "F4", "A5", "B5", "D5"):
        st = rk.setup(name, build_orbit=False)
        errs = []
        for _ in range(5):
            a = rng.uniform(0.5, 2.0, st["d"])
            a[rng.integers(st["d"])] *= 1e-3
            p = np.linalg.solve(st["N"], a)
            Tf, _, _ = rk.formula(st, p)
            To, _, _ = rk.local_totals(st, p)
            errs.append(max(abs(To[c] - Tf[c]) / To[c] for c in st["pairs"]))
        worst3 = max(worst3, max(errs))
        res["P3"][name] = {"worst_rel_err": max(errs)}
        log("P3", name, res["P3"][name])
    res["P3"]["held"] = bool(worst3 < 1e-8)
    res["seconds"] = round(time.time() - T0, 1)
    json.dump(res, open(OUT / "structure_checks.json", "w"), indent=1, default=str)
    for k in ("P1", "P2", "P3"):
        print(k, "HELD" if res[k]["held"] else "FAILED")


if __name__ == "__main__":
    main()
