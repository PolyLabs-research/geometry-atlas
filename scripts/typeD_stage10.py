"""Type D, stage 10 (docs/symmetry/typeD-10-predictions.md): two-row lattices.

V1: the bottom H^(empty; nu) is graded multiplicity-free, every two-row nu = (a, b), a >= b >= 1, 2 <= n <= 12.
V2: every label (irreducible, degree) of the bottom has a level: the orbits xi with the label in H^xi are exactly those below one
    orbit phi(label).
R1: the level function phi, with k = (d - |beta|)/2. R2: labels per level against stage 8's graded pieces (n <= 8).
Characters by traces on the closures (vectorized monomial permutations; character tables as matrices), one prime (2^26 - 5).
Writes data/symmetry/typeD10.json.
Run: OMP_NUM_THREADS=1 uv run python scripts/typeD_stage10.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_modules import monos  # noqa: E402
from typeD_stage2 import name, perm_rep  # noqa: E402
from typeD_stage3 import candidates  # noqa: E402
from typeD_stage5 import closure_spaces  # noqa: E402
from typeD_stage8 import P, character, mono_perm_inv  # noqa: E402
from ladder3_data import partitions, z  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def domain():
    return [(a, n - a) for n in range(2, 13) for a in range(n - 1, (n - 1) // 2, -1) if a >= n - a >= 1]


@lru_cache(maxsize=None)
def mono_codes(n, e):
    ms, _ = monos(n, e)
    M = np.array(ms, dtype=np.int64).reshape(len(ms), n)
    base = (e + 1) ** np.arange(n, dtype=np.int64)
    codes = M @ base
    order = np.argsort(codes)
    return M, base, codes[order], order


@lru_cache(maxsize=None)
def perm_inv_fast(n, e, g):
    """same as stage 8's mono_perm_inv, vectorized: (g.v)[j] = v[Pinv[j]] for the variable permutation a -> g[a]."""
    M, base, sorted_codes, order = mono_codes(n, e)
    ginv = np.empty(n, dtype=np.int64)
    ginv[np.array(g)] = np.arange(n)
    pc = M[:, ginv] @ base
    Pm = order[np.searchsorted(sorted_codes, pc)]
    Pinv = np.empty_like(Pm)
    Pinv[Pm] = np.arange(len(Pm))
    return Pinv


@lru_cache(maxsize=None)
def table(n, k):
    """classes (with representatives) and the matrix chi^lam(rho) chi^mu(sig) / (z(rho) z(sig)) of S_k x S_{n-k}."""
    classes = [(rho, sig) for rho in partitions(k) for sig in partitions(n - k)]
    irreps = [(lam, mu) for lam in partitions(k) for mu in partitions(n - k)]
    T = np.array([[character(lam, rho) * character(mu, sig) / (z(rho) * z(sig)) for rho, sig in classes] for lam, mu in irreps])
    reps = [tuple(perm_rep(rho, sig, k, n)) for rho, sig in classes]
    return irreps, reps, T


def dim_t(alpha, beta, n):
    f = lambda p: character(p, (1,) * sum(p)) if p else 1  # noqa: E731
    return math.comb(n, sum(beta)) * f(alpha) * f(beta)


def nm(lab):
    (alpha, beta), d = lab
    return f"({','.join(map(str, alpha))};{','.join(map(str, beta))})@{d}"


def b_char(nodes, n):
    """{((alpha, beta), degree): multiplicity}, alpha on the non-sign side, beta on the sign side (tuples, no name strings)."""
    out = {}
    for (k, e), sp in nodes.items():
        if not sp.dim:
            continue
        irreps, reps, T = table(n, k)
        piv = np.array(sp.piv)
        rows = np.arange(len(piv))
        tr = []
        for g in reps:
            t = int(sp.E[rows, perm_inv_fast(n, e, g)[piv]].sum() % P)
            tr.append(t if t <= P // 2 else t - P)
        m = T @ np.array(tr, dtype=float)
        for (lam, mu), v in zip(irreps, m):
            mi = round(v)
            assert abs(v - mi) < 1e-6 and mi >= 0, (n, k, e, lam, mu, v)
            if mi:
                key = ((tuple(mu), tuple(lam)), k + 2 * e)
                out[key] = out.get(key, 0) + mi
    return out


def check_fast():
    """the vectorized permutation agrees with stage 8's on small cases."""
    for n, e in [(3, 2), (4, 3), (5, 2), (6, 3)]:
        for k in range(n + 1):
            _, reps, _ = table(n, k)
            for g in reps:
                assert np.array_equal(perm_inv_fast(n, e, g), mono_perm_inv(n, e, g)), (n, e, g)


def main() -> None:
    t0 = time.time()
    check_fast()
    g8 = json.loads((OUT / "typeD8.json").read_text())["per_nu"]
    res, v1_bad, v2_bad, labels_total = {}, [], [], 0
    for nu in domain():
        n = sum(nu)
        X = sorted(candidates(nu))
        L = len(nu)
        al = {x: tuple(x[0]) + (0,) * (L - len(x[0])) for x in X}
        le = lambda a, b: all(p <= q for p, q in zip(a, b))  # noqa: E731
        ch = {x: b_char(closure_spaces(x, n, P), n) for x in X}
        bottom = ((), tuple(nu))
        v1 = all(v == 1 for v in ch[bottom].values())
        if not v1:
            v1_bad.append(str(nu))
        levels, bad = [], []
        for lab in sorted(ch[bottom]):
            labels_total += 1
            M = [x for x in X if ch[x].get(lab, 0) > 0]
            tops = [x for x in M if not any(y != x and le(al[x], al[y]) for y in M)]
            principal = len(tops) == 1 and set(M) == {x for x in X if le(al[x], al[tops[0]])}
            (alpha, beta), d = lab
            levels.append({"alpha": alpha, "beta": beta, "degree": d, "k": (d - sum(beta)) // 2,
                           "level": list(tops[0]) if principal else None, "level_name": name(*tops[0]) if principal else None,
                           "members": len(M), "tops": [name(*t) for t in tops]})
            if not principal:
                bad.append([nm(lab), [name(*t) for t in tops]])
        if bad:
            v2_bad.append([str(nu), bad[:5]])
        # R2: labels per level against stage 8's pieces
        tag = ".".join(map(str, nu))
        r2 = None
        if tag in g8:
            per = {}
            for lv in levels:
                if lv["level_name"]:
                    per[lv["level_name"]] = per.get(lv["level_name"], 0) + dim_t(lv["alpha"], lv["beta"], n)
            r2 = all(per.get(k, 0) == v["G_dim"] for k, v in g8[tag]["pieces"].items())
        res[tag] = {"nu": nu, "orbits": len(X), "V1": v1, "V2": not bad, "R2_matches_stage8": r2, "labels": levels}
        print(f"nu={nu} orbits {len(X)} labels {len(levels)}: V1 {v1}, V2 {not bad}, R2 {r2} [{time.time() - t0:.0f}s]",
              flush=True)
    summ = {"nu": len(res), "labels": labels_total, "V1_failures": v1_bad, "V2_failures": v2_bad,
            "V1": len(res) == 36 and not v1_bad, "V2": len(res) == 36 and not v2_bad,
            "R2_all": all(r["R2_matches_stage8"] in (True, None) for r in res.values()), "seconds": round(time.time() - t0)}
    print(json.dumps(summ, indent=1), flush=True)
    (OUT / "typeD10.json").write_text(json.dumps({"summary": summ, "per_nu": res}, indent=1, default=str))


if __name__ == "__main__":
    main()
