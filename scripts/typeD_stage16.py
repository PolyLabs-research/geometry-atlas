"""Type D, stage 16 (docs/symmetry/typeD-16-predictions.md): checks for the proof of the (a,1,1) route rule.

The model (Step 1): H^(t,s)_{[k],e} = x^[k] Theta_O(M_{t,s}), M_{t,s} = sum over triples C with j = |C cap [k]| in J of Q_t(C, e):
  e=0: 1;  e=1: y_p - y_q;  e=2: w_p = (y_q - y_r)(10 y_p - 3 y_q - 3 y_r);  e=3: V(C);  D-type keeps only the parts of Step 1(b).
Z1: the model equals the closures (a = 2..10). Z2: the route rule in the model, by characters (a = 2..14).
Z3: the e = 2 tables for T2, A2, B2 (3 <= k, l <= 6). Z4: copy levels form principal down-sets (a = 2..14).
Writes data/symmetry/typeD16.json.
Run: OMP_NUM_THREADS=1 .venv/bin/python scripts/typeD_stage16.py
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_modules import Space, monos, to_vec  # noqa: E402
from typeD_stage3 import candidates  # noqa: E402
from typeD_stage5 import closure_spaces  # noqa: E402
from typeD_stage8 import P  # noqa: E402
from typeD_stage10 import b_char  # noqa: E402
from typeD_stage15 import pad, routes, triple_tables, ts  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def poly_mul(f, g):
    out = {}
    for m1, c1 in f.items():
        for m2, c2 in g.items():
            key = tuple(a + b for a, b in zip(m1, m2))
            out[key] = out.get(key, 0) + c1 * c2
    return {m: c for m, c in out.items() if c}


def lin(n, coeffs):
    """sum of c * y_i as a polynomial dict."""
    out = {}
    for i, c in coeffs.items():
        m = [0] * n
        m[i] = 1
        out[tuple(m)] = out.get(tuple(m), 0) + c
    return {m: c for m, c in out.items() if c}


def w(n, p, q, r):
    return poly_mul(lin(n, {q: 1, r: -1}), lin(n, {p: 10, q: -3, r: -3}))


def vdm(n, p, q, r):
    f = poly_mul(lin(n, {p: 1, q: -1}), lin(n, {p: 1, r: -1}))
    return poly_mul(f, lin(n, {q: 1, r: -1}))


def local_polys(n, k, e, t, C):
    """Q_t(C, e) for the triple C (sorted), sign set [k]."""
    p, q, r = C
    j = sum(1 for c in C if c < k)
    if e == 0:
        return [{tuple([0] * n): 1}] if (t == 0 or j <= 2) else []
    if e == 1:
        full = [lin(n, {p: 1, q: -1}), lin(n, {p: 1, r: -1})]
        if t == 0:
            return full
        if j == 2:
            s1, s2 = [c for c in C if c < k]
            return [lin(n, {s1: 1, s2: -1})]
        return full if j <= 1 else []
    if e == 2:
        full = [w(n, p, q, r), w(n, q, r, p)]
        if t == 0:
            return full
        if j == 1:
            sp = [c for c in C if c < k][0]
            o1, o2 = [c for c in C if c >= k]
            return [w(n, sp, o1, o2)]
        return full if j == 0 else []
    if e == 3:
        return [vdm(n, p, q, r)] if (t == 0 or j == 0) else []
    raise ValueError(e)


def model_space(n, k, e, t, J):
    vecs = [to_vec(f, n, e, P) for C in itertools.combinations(range(n), 3) if sum(1 for c in C if c < k) in J
            for f in local_polys(n, k, e, t, C)]
    sp = Space(len(monos(n, e)[0]), P)
    if vecs:
        sp.add(np.array(vecs, dtype=np.int64))
    return sp


def theta_O(n, k, e):
    ms, _ = monos(n, e)
    return np.array([int(np.prod([1 + 2 * m[i] for i in range(k, n)])) for m in ms], dtype=np.int64)


def J_of(n, k, a, s):
    return {j for j in range(4) if j <= k and 3 - j <= n - k and k - j <= a - 1 - s}


def same_space(A, B):
    """A, B: Space objects in the same ambient space."""
    if A.dim != B.dim:
        return False
    if A.dim == 0:
        return True
    tmp = Space(A.N, A.p)
    tmp.add(A.E.copy())
    tmp.add(B.E.copy())
    return tmp.dim == A.dim


def z1(res):
    for a in range(2, 11):
        nu, n = (a, 1, 1), a + 2
        ok = total = 0
        for x in [(tuple(l), tuple(m)) for l, m in candidates(nu)]:
            t, s = ts(x)
            cl = closure_spaces(x, n, P)
            for k in range(n + 1):
                for e in range(4):
                    J = J_of(n, k, a, s)
                    mod = model_space(n, k, e, t, J)
                    if mod.dim:
                        mod.E = (mod.E * theta_O(n, k, e)) % P
                        sp2 = Space(mod.N, P)
                        sp2.add(mod.E)
                        mod = sp2
                    clo = cl.get((k, e), Space(len(monos(n, e)[0]), P))
                    total += 1
                    if same_space(mod, clo):
                        ok += 1
                    elif len(res["Z1"]["fail"]) < 20:
                        res["Z1"]["fail"].append({"a": a, "t": t, "s": s, "k": k, "e": e, "model": mod.dim, "closure": clo.dim})
        res["Z1"]["cases"] += total
        res["Z1"]["ok"] += ok
        print(f"Z1 a={a}: {ok}/{total}", flush=True)


def model_nodes(n, a, t, s):
    nodes = {}
    for k in range(n + 1):
        for e in range(4):
            sp = model_space(n, k, e, t, J_of(n, k, a, s))
            if sp.dim:
                nodes[(k, e)] = sp
    return nodes


def join(x, y):
    t = max(x[0], y[0])
    return (t, max(x[0] + x[1], y[0] + y[1]) - t)


def z2_z4(res, TT, amax):
    for a in range(2, amax + 1):
        n = a + 2
        ta = time.time()
        orbits = [(t, s) for t in (0, 1) for s in range(a)]
        ch = {xs: b_char(model_nodes(n, a, *xs), n) for xs in orbits}
        bottom = ch[(0, 0)]
        ok = total = 0
        for (chi, d), m in bottom.items():
            al, be = chi
            e = (d - sum(be)) // 2
            h = {}
            for (t, s) in orbits:
                got = ch[(t, s)].get((chi, d), 0)
                h[(t, s)] = got
                total += 1
                if got == min(m, routes(TT, al, be, e, t, s, a)):
                    ok += 1
                elif len(res["Z2"]["fail"]) < 20:
                    res["Z2"]["fail"].append({"a": a, "alpha": al, "beta": be, "d": d, "t": t, "s": s, "got": got,
                                              "rule": min(m, routes(TT, al, be, e, t, s, a))})
            res["Z4"]["labels"] += 1
            good = True
            for r in range(1, m + 1):
                A = {xs for xs in orbits if h[xs] >= r}
                if any(join(x, y) not in A for x in A for y in A):
                    good = False
            res["Z4"]["ok"] += int(good)
            if not good and len(res["Z4"]["fail"]) < 10:
                res["Z4"]["fail"].append({"a": a, "alpha": al, "beta": be, "d": d})
        res["Z2"]["cases"] += total
        res["Z2"]["ok"] += ok
        print(f"Z2 a={a} n={n}: {ok}/{total}; Z4 so far {res['Z4']['ok']}/{res['Z4']['labels']} [{time.time() - ta:.1f} s]",
              flush=True)


EXPECTED_Z3 = {
    "T2": {0: {3: 0, 2: 1, 1: 1, 0: 0}, 1: {3: 0, 2: 0, 1: 0, 0: 0}},
    "A2": {0: {3: 1, 2: 2, 1: 1, 0: 0}, 1: {3: 0, 2: 0, 1: 0, 0: 0}},
    "B2": {0: {3: 0, 2: 1, 1: 2, 0: 1}, 1: {3: 0, 2: 0, 1: 1, 0: 1}},
}


def z3(res):
    for k in range(3, 7):
        for l in range(3, 7):
            n = k + l
            labels = {"T2": (((l,), (k,)), k + 4), "A2": (((l,), (k - 1, 1)), k + 4), "B2": (((l - 1, 1), (k,)), k + 4)}
            for t in (0, 1):
                for j in range(4):
                    sp = model_space(n, k, 2, t, {j})
                    chj = b_char({(k, 2): sp}, n) if sp.dim else {}
                    for name, lab in labels.items():
                        got = chj.get(lab, 0)
                        want = EXPECTED_Z3[name][t][j]
                        res["Z3"]["cases"] += 1
                        if got == want:
                            res["Z3"]["ok"] += 1
                        elif len(res["Z3"]["fail"]) < 20:
                            res["Z3"]["fail"].append({"k": k, "l": l, "t": t, "j": j, "label": name, "got": got, "want": want})
    print(f"Z3: {res['Z3']['ok']}/{res['Z3']['cases']}", flush=True)


def main() -> None:
    t0 = time.time()
    amax = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    TT = triple_tables()
    res = {k: {"cases": 0, "ok": 0, "fail": []} for k in ("Z1", "Z2", "Z3")}
    res["Z4"] = {"labels": 0, "ok": 0, "fail": []}
    z1(res)
    z3(res)
    z2_z4(res, TT, amax)
    for key in ("Z1", "Z2", "Z3"):
        res[key]["held"] = res[key]["cases"] > 0 and res[key]["ok"] == res[key]["cases"]
    res["Z4"]["held"] = res["Z4"]["labels"] > 0 and res["Z4"]["ok"] == res["Z4"]["labels"]
    res["amax"] = amax
    res["seconds"] = round(time.time() - t0, 1)
    (OUT / "typeD16.json").write_text(json.dumps(res, indent=1, default=list))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "fail"} if isinstance(v, dict) else v
                      for k, v in res.items()}, indent=1))


if __name__ == "__main__":
    main()
