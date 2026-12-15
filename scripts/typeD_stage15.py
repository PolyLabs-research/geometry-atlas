"""Type D, stage 15 (docs/symmetry/typeD-15-predictions.md): the family nu = (a, 1, 1) and the route rule.

Orbits xi = (lam'; mu') with lam' = (t + s, t, t): t = 1 when the triple column is D-type, s = number of D-type singletons.
Route rule: [H^(t,s) : chi] = min(m, R), R = number of types (gamma_O; gamma_S) of the triple's harmonics (B3 for t = 0, D3 for
t = 1) at chi's y-degree with alpha/gamma_O and beta/gamma_S horizontal strips and |beta| - |gamma_S| <= a - 1 - s.
F1 (a = 5..10, out of sample) and F1' (a = 2..4): the rule against characters by traces on the closures (Kato-free).
F2: true graded pieces (H^xi modulo the sum of its covers) sum to the bottom. F3: repeated labels come in adjacent pairs.
F4 (n <= 10): ch H^xi equals the exotic row of xi.
The triple tables are computed here too, from the closures of nu = (1, 1, 1).
Writes data/symmetry/typeD15.json.
Run: OMP_NUM_THREADS=1 .venv/bin/python scripts/typeD_stage15.py
"""

from __future__ import annotations

import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from typeD_stage3 import candidates  # noqa: E402
from typeD_stage5 import closure_spaces, copy_space  # noqa: E402
from typeD_stage8 import P  # noqa: E402
from typeD_stage10 import b_char, check_fast  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def pad(p, L):
    return tuple(p) + (0,) * (L - len(p))


def hstrip(lam, mu):
    """lam/mu is a horizontal strip (mu inside lam, interlacing)."""
    L = 8
    l, m = pad(lam, L), pad(mu, L)
    return all(m[i] <= l[i] for i in range(L)) and all(l[i + 1] <= m[i] for i in range(L - 1))


def by_degree(ch):
    out = defaultdict(list)
    for ((al, be), d), c in ch.items():
        assert c == 1, ("triple table not multiplicity-free", al, be, d, c)
        out[(d - sum(be)) // 2].append((al, be))
    return {e: sorted(v) for e, v in out.items()}


def triple_tables():
    n = 3
    bottom, top = ((), (1, 1, 1)), ((1, 1, 1), ())
    TB = by_degree(b_char(closure_spaces(bottom, n, P), n))
    TD = by_degree(b_char(closure_spaces(top, n, P), n))
    return {0: TB, 1: TD}


def ts(x):
    lam = pad(x[0], 3)
    return lam[1], lam[0] - lam[1]


def routes(TT, al, be, e, t, s, a):
    return sum(1 for gO, gS in TT[t].get(e, []) if hstrip(al, gO) and hstrip(be, gS) and sum(be) - sum(gS) <= a - 1 - s)


def sub(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) - v
    return {k: v for k, v in out.items() if v}


def main() -> None:
    t0 = time.time()
    check_fast()
    TT = triple_tables()
    print("triple tables:", json.dumps({t: {e: [list(map(list, g)) for g in v] for e, v in TT[t].items()} for t in TT}),
          flush=True)
    rows = None
    try:
        import typeD_stage14 as s14
        rows, _ = s14.load_tables()
    except Exception as exc:  # pragma: no cover
        print("exotic rows unavailable:", exc, flush=True)
    res = {"per_a": {}, "F1": {"pairs": 0, "ok": 0, "fail": []}, "F1p": {"pairs": 0, "ok": 0, "fail": []},
           "F2": {"a": 0, "ok": 0, "fail": []}, "F3": {"a": 0, "ok": 0, "fail": []}, "F4": {"orbits": 0, "ok": 0, "fail": []}}
    for a in range(2, 11):
        nu = (a, 1, 1)
        n = a + 2
        ta = time.time()
        X = [(tuple(l), tuple(m)) for l, m in candidates(nu)]
        lamp = {x: pad(x[0], 3) for x in X}
        le = lambda u, v: all(p <= q for p, q in zip(lamp[u], lamp[v]))  # noqa: E731
        spaces = {x: closure_spaces(x, n, P) for x in X}
        ch = {x: b_char(spaces[x], n) for x in X}
        bottom = ((), nu)
        B = ch[bottom]
        key = "F1" if a >= 5 else "F1p"
        for (chi, d), m in B.items():
            al, be = chi
            e = (d - sum(be)) // 2
            for x in X:
                t, s = ts(x)
                pred = min(m, routes(TT, al, be, e, t, s, a))
                got = ch[x].get((chi, d), 0)
                res[key]["pairs"] += 1
                if got == pred:
                    res[key]["ok"] += 1
                elif len(res[key]["fail"]) < 20:
                    res[key]["fail"].append({"a": a, "alpha": al, "beta": be, "degree": d, "t": t, "s": s, "got": got, "rule": pred})
        # F2: true graded pieces
        G = {}
        for x in X:
            covers = [y for y in X if y != x and le(x, y) and not any(z not in (x, y) and le(x, z) and le(z, y) for z in X)]
            if not covers:
                G[x] = dict(ch[x])
                continue
            keys = set().union(*[set(spaces[y]) for y in covers])
            summed = {}
            for k in keys:
                have = [spaces[y][k] for y in covers if k in spaces[y]]
                sp = copy_space(have[0])
                for other in have[1:]:
                    sp.add(other.E)
                summed[k] = sp
            G[x] = sub(ch[x], b_char(summed, n))
            if any(v < 0 for v in G[x].values()):
                res["F2"]["fail"].append({"a": a, "xi": [list(x[0]), list(x[1])], "why": "negative piece"})
        total = defaultdict(int)
        for x in X:
            for k, v in G[x].items():
                total[k] += v
        f2 = {k: v for k, v in total.items() if v} == B
        res["F2"]["a"] += 1
        res["F2"]["ok"] += int(f2)
        if not f2:
            res["F2"]["fail"].append({"a": a, "why": "pieces do not sum to the bottom"})
        # F3: repeated labels come in adjacent pairs
        pairs_ok, repeated = True, 0
        for (chi, d), m in B.items():
            if m < 2:
                continue
            repeated += 1
            lv = [ts(x) for x in X for _ in range(G[x].get((chi, d), 0))]
            ok = m == 2 and len(lv) == 2 and lv[0][0] == lv[1][0] and abs(lv[0][1] - lv[1][1]) == 1
            if not ok:
                pairs_ok = False
                if len(res["F3"]["fail"]) < 10:
                    res["F3"]["fail"].append({"a": a, "label": [list(chi[0]), list(chi[1])], "degree": d, "m": m, "levels": lv})
        res["F3"]["a"] += 1
        res["F3"]["ok"] += int(pairs_ok)
        # F4: exotic rows
        f4 = None
        if rows is not None and n <= 10:
            f4 = 0
            for x in X:
                res["F4"]["orbits"] += 1
                if ch[x] == rows[n].row(x):
                    res["F4"]["ok"] += 1
                    f4 += 1
                elif len(res["F4"]["fail"]) < 10:
                    res["F4"]["fail"].append({"a": a, "xi": [list(x[0]), list(x[1])]})
        lv_all = Counter()
        res["per_a"][a] = {"n": n, "orbits": len(X), "labels": len(B), "repeated": repeated,
                           "bottom_dim_by_traces": None, "F2": f2, "F3": pairs_ok, "F4_orbits_ok": f4,
                           "seconds": round(time.time() - ta, 1)}
        print(f"a={a} n={n}: {len(X)} orbits, {len(B)} labels ({repeated} repeated); F2 {f2}, F3 {pairs_ok}, F4 {f4}; "
              f"F1 so far {res['F1']['ok']}/{res['F1']['pairs']}, F1' {res['F1p']['ok']}/{res['F1p']['pairs']} "
              f"[{time.time() - ta:.1f} s]", flush=True)
    res["F1"]["held"] = res["F1"]["pairs"] > 0 and res["F1"]["ok"] == res["F1"]["pairs"]
    res["F1p"]["held"] = res["F1p"]["pairs"] == 960 and res["F1p"]["ok"] == 960
    res["F2"]["held"] = res["F2"]["a"] == 9 and res["F2"]["ok"] == 9 and not res["F2"]["fail"]
    res["F3"]["held"] = res["F3"]["a"] == 9 and res["F3"]["ok"] == 9
    res["F4"]["held"] = res["F4"]["orbits"] > 0 and res["F4"]["ok"] == res["F4"]["orbits"]
    res["triple_tables"] = {str(t): {str(e): [[list(g[0]), list(g[1])] for g in v] for e, v in TT[t].items()} for t in TT}
    res["seconds"] = round(time.time() - t0, 1)
    (OUT / "typeD15.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "fail"} if isinstance(v, dict) and k != "per_a" and
                      k != "triple_tables" else v for k, v in res.items() if k not in ("per_a", "triple_tables")}, indent=1))


if __name__ == "__main__":
    main()
