"""Type D, stage 18 (docs/symmetry/typeD-18-predictions.md): the general fixed-degree model and its blocks.

Local spaces: for a column of length c and type T (B: closure of (0; 1^c), D: of (1^c; 0)), the y-part of its piece with sign set
[j] in y-degree e, untwisted by Theta^{-1} on the last c - j coordinates.
M_xi(k, e): span over placements of the long columns of products of local polynomials (single boxes carry no y; inside [k] they must
be mu'-singletons). K1: x^[k] Theta_O(M) equals the closure piece. Blocks: one isotypic type per long column; R_real(chi) = sum over
blocks of the multiplicity of chi in the block's span. K2: [H^xi : chi] = min(m, R_real). Domain: 3 <= n <= 7, |Y| <= 840.
Writes data/symmetry/typeD18.json.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_modules import Space, monos  # noqa: E402
from ladder3_data import partitions  # noqa: E402
from typeD_stage3 import candidates  # noqa: E402
from typeD_stage5 import closure_spaces  # noqa: E402
from typeD_stage8 import P, character  # noqa: E402
from typeD_stage10 import b_char  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def conj(p):
    return tuple(sum(1 for x in p if x > i) for i in range(p[0])) if p else ()


def theta(m, start):
    return math.prod(1 + 2 * m[i] for i in range(start, len(m)))


def vec_to_poly(v, n, e):
    ms, _ = monos(n, e)
    return {ms[i]: int(c) for i, c in enumerate(v) if c}


def space_from_polys(polys, n, e):
    sp = Space(len(monos(n, e)[0]), P)
    if polys:
        _, idx = monos(n, e)
        M = np.zeros((len(polys), len(idx)), dtype=np.int64)
        for r, f in enumerate(polys):
            for m, c in f.items():
                M[r, idx[m]] = (M[r, idx[m]] + c) % P
        sp.add(M)
    return sp


@lru_cache(maxsize=None)
def local(c, T):
    """{(j, e): list of polynomials in c variables (first j = sign coordinates)}, untwisted."""
    x = ((), (1,) * c) if T == "B" else ((1,) * c, ())
    out = {}
    for (j, e), sp in closure_spaces(x, c, P).items():
        polys = []
        for row in sp.E:
            f = vec_to_poly(row, c, e)
            polys.append({m: (v * pow(theta(m, j) % P, P - 2, P)) % P for m, v in f.items()})
        out[(j, e)] = polys
    return out


def perm_poly(f, g):
    """substitute variable a -> g[a]."""
    out = {}
    for m, v in f.items():
        mm = [0] * len(m)
        for a, ex in enumerate(m):
            mm[g[a]] = ex
        out[tuple(mm)] = (out.get(tuple(mm), 0) + v) % P
    return out


@lru_cache(maxsize=None)
def isotypic(c, T, j, e):
    """{(gO, gS): list of polynomials spanning the isotypic part of type gS (on [j]) x gO (on the rest)}."""
    polys = local(c, T).get((j, e), [])
    if not polys:
        return {}
    G = [(p, q) for p in itertools.permutations(range(j)) for q in itertools.permutations(range(j, c))]
    order = len(G)

    def ctype(perm, base):
        seen, lens = set(), []
        for a in range(len(perm)):
            if a in seen:
                continue
            L, b = 0, a
            while b not in seen:
                seen.add(b)
                b = perm[b] - base
                L += 1
            lens.append(L)
        return tuple(sorted(lens, reverse=True))

    out = {}
    for gS in (partitions(j) if j else [()]):
        for gO in (partitions(c - j) if c - j else [()]):
            dim = (character(tuple(gS), (1,) * j) if j else 1) * (character(tuple(gO), (1,) * (c - j)) if c - j else 1)
            proj = []
            for f in polys:
                acc = {}
                for p, q in G:
                    w = (character(tuple(gS), ctype(p, 0)) if j else 1) * (character(tuple(gO), ctype(q, j)) if c - j else 1)
                    if w == 0:
                        continue
                    g = list(p) + list(q)
                    for m, v in perm_poly(f, g).items():
                        acc[m] = (acc.get(m, 0) + w * v) % P
                coef = dim * pow(order, P - 2, P) % P
                proj.append({m: v * coef % P for m, v in acc.items() if v * coef % P})
            sp = space_from_polys([f for f in proj if f], c, e)
            if sp.dim:
                out[(tuple(gO), tuple(gS))] = [vec_to_poly(r, c, e) for r in sp.E]
    return out


def long_columns(x):
    """[(c, T)] for the columns of length >= 2 of xi = (lam, mu); and the numbers of single-box columns (B, D)."""
    lam, mu = x
    cols = [(c, "D") for c in conj(lam) if c >= 2] + [(c, "B") for c in conj(mu) if c >= 2]
    sB = sum(1 for c in conj(mu) if c == 1)
    sD = sum(1 for c in conj(lam) if c == 1)
    return sorted(cols), sB, sD


def placements(n, cols):
    """all ways to place the long columns on disjoint coordinate sets (tuples of sorted tuples)."""
    def rec(i, free):
        if i == len(cols):
            yield ()
            return
        for C in itertools.combinations(sorted(free), cols[i][0]):
            for rest in rec(i + 1, free - set(C)):
                yield (C,) + rest
    yield from rec(0, set(range(n)))


def embed(f, C, k, n):
    """a local polynomial on column C (local sign coordinates first) as a polynomial in n variables."""
    Sp = [a for a in C if a < k]
    Op = [a for a in C if a >= k]
    order = Sp + Op
    out = {}
    for m, v in f.items():
        mm = [0] * n
        for a, ex in enumerate(m):
            mm[order[a]] = ex
        out[tuple(mm)] = v
    return out


def poly_prod(fs):
    out = {(): 1}
    first = True
    for f in fs:
        if first:
            out = dict(f)
            first = False
            continue
        new = {}
        for m1, v1 in out.items():
            for m2, v2 in f.items():
                key = tuple(a + b for a, b in zip(m1, m2))
                new[key] = (new.get(key, 0) + v1 * v2) % P
        out = new
    return out


def span_block(n, k, e, cols, sB, choice):
    """span over placements of products; choice[i] = (j, e_i, polys) for long column i (polys in its local variables)."""
    polys = []
    for pl in placements(n, cols):
        if any(sum(1 for a in C if a < k) != choice[i][0] for i, C in enumerate(pl)):
            continue
        covered_S = sum(choice[i][0] for i in range(len(cols)))
        if k - covered_S > sB or k - covered_S < 0:
            continue
        lists = [[embed(f, C, k, n) for f in choice[i][2]] for i, C in enumerate(pl)]
        for combo in itertools.product(*lists):
            p = poly_prod(combo) if combo else {tuple([0] * n): 1}
            if p:
                polys.append(p)
    return space_from_polys(polys, n, e)


def degree_splits(e, cols, local_keys):
    """all (j_i, e_i) per long column with sum e_i = e, from the available local pieces."""
    opts = [sorted({(j, ee) for (j, ee) in local_keys[i]}) for i in range(len(cols))]
    for combo in itertools.product(*opts):
        if sum(ee for _, ee in combo) == e:
            yield combo


def same_space(A, B):
    if A.dim != B.dim:
        return False
    if A.dim == 0:
        return True
    t = Space(A.N, P)
    t.add(A.E.copy())
    t.add(B.E.copy())
    return t.dim == A.dim


def twisted(sp, n, k, e):
    if not sp.dim:
        return sp
    ms, _ = monos(n, e)
    th = np.array([theta(m, k) % P for m in ms], dtype=np.int64)
    out = Space(sp.N, P)
    out.add((sp.E * th) % P)
    return out


TARGETS = {((2, 1, 1, 1), ((2, 1, 1, 1), ())), ((2, 2, 1), ((1, 1, 1), (1, 1)))}


def main() -> None:
    t0 = time.time()
    res = {"K1": {"cases": 0, "ok": 0, "fail": []}, "K2": {"cases": 0, "ok": 0, "fail": []}, "per_nu": {}, "targets": [],
           "kills": {"blocks": 0, "dead": 0}}
    for n in range(3, 8):
        for nu in [tuple(p) for p in partitions(n)]:
            if math.factorial(n) // math.prod(math.factorial(v) for v in nu) > 840:
                continue
            if nu == (1,) * 6:
                continue                                   # amendment A2
            X = [(tuple(l), tuple(m)) for l, m in candidates(nu)]
            if len(X) < 2:
                continue
            tn = time.time()
            bot = closure_spaces(((), nu), n, P)
            mult = {key: b_char({key: sp}, n) for key, sp in bot.items()}
            agree = cases = 0
            for x in X:
                cols, sB, sD = long_columns(x)
                cl = closure_spaces(x, n, P)
                lk = [list(local(c, T).keys()) for c, T in cols]
                for (k, e), bsp in bot.items():
                    # K1: the model with full local spaces
                    polys_choice_full = []
                    M = Space(bsp.N, P)
                    for split in degree_splits(e, cols, lk):
                        choice = [(j, ee, local(c, T)[(j, ee)]) for (c, T), (j, ee) in zip(cols, split)]
                        sp = span_block(n, k, e, cols, sB, choice)
                        if sp.dim:
                            M.add(sp.E.copy())
                    if not cols and e == 0 and k <= sB:
                        M = space_from_polys([{tuple([0] * n): 1}], n, 0)
                    clo = cl.get((k, e), Space(bsp.N, P))
                    res["K1"]["cases"] += 1
                    if same_space(twisted(M, n, k, e), clo):
                        res["K1"]["ok"] += 1
                    elif len(res["K1"]["fail"]) < 20:
                        res["K1"]["fail"].append({"nu": nu, "xi": [list(x[0]), list(x[1])], "k": k, "e": e})
                    # K2: blocks
                    true = b_char({(k, e): clo}, n) if clo.dim else {}
                    Rreal, blocks_info = Counter(), []
                    for split in degree_splits(e, cols, lk):
                        iso = [isotypic(c, T, j, ee) for (c, T), (j, ee) in zip(cols, split)]
                        for types in itertools.product(*[sorted(d.keys()) for d in iso]):
                            sig = sorted(zip(cols, split, types))
                            if list(zip(cols, split, types)) != sig and any(cols[i] == cols[i + 1] for i in range(len(cols) - 1)):
                                continue
                            choice = [(j, ee, iso[i][t]) for i, ((j, ee), t) in enumerate(zip(split, types))]
                            sp = span_block(n, k, e, cols, sB, choice)
                            got = b_char({(k, e): sp}, n) if sp.dim else {}
                            res["kills"]["blocks"] += 1
                            if not got:
                                res["kills"]["dead"] += 1
                            for lab, v in got.items():
                                Rreal[lab] += v
                            if (nu, x) in TARGETS:
                                blocks_info.append({"split": [list(s) for s in split], "types": [[list(a), list(b)] for a, b in types],
                                                    "realised": {f"{list(l[0][0])};{list(l[0][1])}@{l[1]}": v for l, v in got.items()}})
                    for lab, m in mult[(k, e)].items():
                        t, r = true.get(lab, 0), Rreal.get(lab, 0)
                        res["K2"]["cases"] += 1
                        cases += 1
                        if t == min(m, r):
                            res["K2"]["ok"] += 1
                            agree += 1
                        elif len(res["K2"]["fail"]) < 30:
                            res["K2"]["fail"].append({"nu": nu, "xi": [list(x[0]), list(x[1])], "label": [list(lab[0][0]), list(lab[0][1])],
                                                      "d": lab[1], "m": m, "R_real": r, "true": t})
                    if (nu, x) in TARGETS and blocks_info:
                        res["targets"].append({"nu": nu, "xi": [list(x[0]), list(x[1])], "k": k, "e": e, "blocks": blocks_info})
            res["per_nu"][",".join(map(str, nu))] = {"cases": cases, "agree": agree, "seconds": round(time.time() - tn, 1)}
            print(f"nu={nu}: K2 {agree}/{cases}; K1 so far {res['K1']['ok']}/{res['K1']['cases']} [{time.time() - tn:.1f} s]",
                  flush=True)
    for key in ("K1", "K2"):
        res[key]["held"] = res[key]["cases"] > 0 and res[key]["ok"] == res[key]["cases"]
    res["seconds"] = round(time.time() - t0, 1)
    (OUT / "typeD18.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "fail"} for k, v in res.items()
                      if k in ("K1", "K2", "kills")}, indent=1))
    print("first K2 failures:", json.dumps(res["K2"]["fail"][:5]))


if __name__ == "__main__":
    main()
