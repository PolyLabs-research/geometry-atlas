"""Type D, stage 6 (docs/symmetry/typeD-6-predictions.md): the lattice law for Shoji's modules on Xi(nu).

Xi(nu) = {(lam'; mu') : lam' + mu' = nu part by part}, ordered by lam' part by part; H^xi = D(V^xi).
K1: f_eta in H^xi exactly when xi < eta (every ordered pair of distinct orbits).
K2: dim(H^xi + H^eta) = dim H^xi + dim H^eta - dim H^{xi v eta} in every piece (k, e), for incomparable pairs.
K3: dim of the sum over an antichain S = sum_{T nonempty in S} (-1)^{|T|-1} dim H^{v T} in every piece, |S| >= 3.
R1: dimensions of G_xi = H^xi / (sum of H^eta over the covers eta of xi).
Domain: nu |- n, 2 <= n <= 11, |Y| <= 840 (81 nu, 849 orbits).
Steps: run I   (I = 0, 1: one prime each, side by side) -> data/symmetry/typeD6_p<I>.json
       judge                                             -> data/symmetry/typeD6.json
Run: OMP_NUM_THREADS=1 uv run python scripts/typeD_stage6.py run 0
"""

from __future__ import annotations

import json
import math
from itertools import combinations
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_modules import Space, matmul_modp  # noqa: E402
from exotic_proof_2 import PRIMES  # noqa: E402
from ladder3_data import partitions  # noqa: E402
from typeD_stage2 import name  # noqa: E402
from typeD_stage3 import candidates  # noqa: E402
from typeD_stage4 import join  # noqa: E402
from typeD_stage5 import closure_spaces, gen_vector, key_str  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def domain():
    out = []
    for n in range(2, 12):
        for nu in partitions(n):
            if math.factorial(n) // math.prod(math.factorial(v) for v in nu) <= 840:
                out.append(tuple(nu))
    return sorted(out, key=lambda nu: (sum(nu), math.factorial(sum(nu)) // math.prod(math.factorial(v) for v in nu), nu))


def le(a, b):
    return all(p <= q for p, q in zip(a, b))


def antichains(X, al, min_size=3):
    inc = {(x, y) for x in X for y in X if x != y and not (le(al[x], al[y]) or le(al[y], al[x]))}
    out = []

    def ext(ch, start):
        for j in range(start, len(X)):
            if all((c, X[j]) in inc for c in ch):
                c2 = ch + [X[j]]
                if len(c2) >= min_size:
                    out.append(c2)
                ext(c2, j + 1)

    ext([], 0)
    return out


def member(v, sp, p):
    if sp is None or sp.dim == 0:
        return not np.any(v % p)
    r = (v - matmul_modp(v[None, sp.piv], sp.E, p)[0]) % p
    return not np.any(r)


def rank_of(mats, ncols, p):
    s = Space(ncols, p)
    for M in mats:
        if M is not None and M.shape[0]:
            s.add(M)
    return s.dim


def true_dim(dims, n):
    return sum(v * math.comb(n, k) for (k, _), v in dims.items())


def run_nu(nu, p):
    n = sum(nu)
    X = sorted(candidates(nu))
    L = len(nu)
    al = {x: tuple(x[0]) + (0,) * (L - len(x[0])) for x in X}
    bottom = ((), tuple(nu))
    assert bottom in X
    sp = {x: closure_spaces(x, n, p) for x in X}
    gen = {x: gen_vector(x, n, p) for x in X}
    dims = {x: {key: s.dim for key, s in sp[x].items()} for x in X}
    # K1: membership of generators
    k1_bad, k1_tests = [], 0
    inside = {}
    for x in X:
        for y in X:
            if x == y:
                continue
            k0, e0, v = gen[y]
            got = member(v, sp[x].get((k0, e0)), p)
            inside[(x, y)] = got
            k1_tests += 1
            if got != le(al[x], al[y]):
                k1_bad.append([name(*x), name(*y), got])
    # coordinates in the bottom's basis when every generator lies in H^bottom
    in_bottom = all(inside[(bottom, y)] for y in X if y != bottom)
    if in_bottom:
        coords = {x: {key: s.E[:, sp[bottom][key].piv] for key, s in sp[x].items()} for x in X}
        ncols = {key: s.dim for key, s in sp[bottom].items()}
    else:
        coords = {x: {key: s.E for key, s in sp[x].items()} for x in X}
        ncols = {}

    def ncol(key):
        if in_bottom:
            return ncols[key]
        return next(coords[x][key].shape[1] for x in X if key in coords[x])

    # K2: incomparable pairs
    k2_bad, k2_tests = [], 0
    for i, x in enumerate(X):
        for y in X[i + 1:]:
            if le(al[x], al[y]) or le(al[y], al[x]):
                continue
            k2_tests += 1
            j = join(nu, [x, y])
            bad = []
            for key in set(dims[x]) | set(dims[y]) | set(dims[j]):
                s = rank_of([coords[x].get(key), coords[y].get(key)], ncol(key), p)
                if s != dims[x].get(key, 0) + dims[y].get(key, 0) - dims[j].get(key, 0):
                    bad.append(key_str(key))
            if bad:
                k2_bad.append([name(*x), name(*y), name(*j), sorted(bad)[:5]])
    # K3: antichains of size >= 3
    k3_bad, k3_tests = [], 0
    for S in antichains(X, al):
        k3_tests += 1
        joins = []
        for r in range(1, len(S) + 1):
            for T in combinations(S, r):
                joins.append(((-1) ** (r - 1), join(nu, list(T))))
        keys = set().union(*[set(dims[x]) for x in S], *[set(dims[jj]) for _, jj in joins])
        bad = []
        for key in keys:
            s = rank_of([coords[x].get(key) for x in S], ncol(key), p)
            ie = sum(sg * dims[jj].get(key, 0) for sg, jj in joins)
            if s != ie:
                bad.append(key_str(key))
        if bad:
            k3_bad.append([[name(*x) for x in S], sorted(bad)[:5]])
    # R1: graded pieces over the covers
    covers = {x: [y for y in X if y != x and le(al[x], al[y]) and
                  not any(z not in (x, y) and le(al[x], al[z]) and le(al[z], al[y]) for z in X)] for x in X}
    g = {}
    for x in X:
        tot = 0
        for key, d in dims[x].items():
            c = rank_of([coords[y].get(key) for y in covers[x]], ncol(key), p) if covers[x] else 0
            tot += math.comb(n, key[0]) * (d - c)
        g[name(*x)] = tot
    return {"nu": nu, "orbits": len(X), "in_bottom": in_bottom,
            "dims": {name(*x): {key_str(k): v for k, v in sorted(dims[x].items())} for x in X},
            "true_dims": {name(*x): true_dim(dims[x], n) for x in X},
            "K1_tests": k1_tests, "K1_bad": k1_bad, "K2_tests": k2_tests, "K2_bad": k2_bad,
            "K3_tests": k3_tests, "K3_bad": k3_bad, "R1_graded_dims": g,
            "covers": {name(*x): [name(*y) for y in covers[x]] for x in X}}


def run(idx: int) -> None:
    p = PRIMES[idx]
    path = OUT / f"typeD6_p{idx}.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    t0 = time.time()
    for nu in domain():
        tag = ".".join(map(str, nu))
        if tag in res:
            continue
        t1 = time.time()
        r = run_nu(nu, p)
        r["seconds"] = round(time.time() - t1)
        res[tag] = r
        path.write_text(json.dumps(res, indent=1, default=str))
        print(f"p={p} nu={nu} orbits {r['orbits']} in_bottom {r['in_bottom']}: K1 {r['K1_tests'] - len(r['K1_bad'])}/{r['K1_tests']}, "
              f"K2 {r['K2_tests'] - len(r['K2_bad'])}/{r['K2_tests']}, K3 {r['K3_tests'] - len(r['K3_bad'])}/{r['K3_tests']} "
              f"[{r['seconds']}s, total {time.time() - t0:.0f}s]", flush=True)


def judge() -> None:
    a, b = (json.loads((OUT / f"typeD6_p{i}.json").read_text()) for i in (0, 1))
    tags = [".".join(map(str, nu)) for nu in domain()]
    missing = [t for t in tags if t not in a or t not in b]
    agree = all(a[t]["dims"] == b[t]["dims"] and a[t]["K1_bad"] == b[t]["K1_bad"] and a[t]["K2_bad"] == b[t]["K2_bad"]
                and a[t]["K3_bad"] == b[t]["K3_bad"] and a[t]["R1_graded_dims"] == b[t]["R1_graded_dims"]
                for t in tags if t in a and t in b)
    tot = {k: sum(a[t][k] for t in tags if t in a) for k in ("K1_tests", "K2_tests", "K3_tests")}
    bad = {k: sum(len(a[t][k]) + len(b[t][k]) for t in tags if t in a and t in b) for k in ("K1_bad", "K2_bad", "K3_bad")}
    summ = {"nu": len(tags), "missing": missing, "primes_agree": agree, "orbits": sum(a[t]["orbits"] for t in tags if t in a),
            **tot, **bad, "all_in_bottom": all(a[t]["in_bottom"] for t in tags if t in a),
            "K1": not missing and agree and bad["K1_bad"] == 0 and tot["K1_tests"] == 11248,
            "K2": not missing and agree and bad["K2_bad"] == 0 and tot["K2_tests"] == 808,
            "K3": not missing and agree and bad["K3_bad"] == 0 and tot["K3_tests"] == 182,
            "R1_negative": [t for t in tags if t in a and any(v < 0 for v in a[t]["R1_graded_dims"].values())]}
    out = {"summary": summ, "per_nu": {t: {k: a[t][k] for k in ("nu", "orbits", "true_dims", "R1_graded_dims", "covers",
                                                                 "K1_bad", "K2_bad", "K3_bad", "seconds")} for t in tags if t in a}}
    (OUT / "typeD6.json").write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps(summ, indent=1), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(int(sys.argv[2]))
    else:
        judge()
