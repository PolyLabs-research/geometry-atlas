"""Type D, stage 3 (docs/symmetry/typeD-3-predictions.md): the rule for the half orbits, tested in-sample and out of sample.

Rule: Xi(nu) = {(lam'; mu') : lam'_i + mu'_i = nu_i}, B(nu) = 2 n(nu) + floor(n/2), M(nu) = the xi' in Xi(nu) with b(xi') <= B(nu) and
b(xi') largest.
  odd:  T1 (n = 3, 5, and n = 7 with |Y| <= 210) and T2 (n = 7 with 210 < |Y| <= 840, n = 9 with |Y| <= 504): H1a (top degree and
        top piece = M(nu)) and H1b (an exotic row matches iff |M(nu)| = 1, and then it is that row).
  even: T3 (n = 4, 6) and T4 (n = 8 with |Y| <= 420): H2 (an induced exotic row in M(nu) matches iff M(nu) is one swap class
        {xi', swap xi'}, xi' != swap xi'); T5 (very even, |Y| <= 420): top degree b(alpha; alpha), top dimension half of
        dim chi^(alpha;alpha), character not tau-invariant.
Writes data/symmetry/typeD3.json.
Run: OMP_NUM_THREADS=2 uv run python scripts/typeD_stage3.py odd|even
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_compare import trim  # noqa: E402
from ladder3_data import character  # noqa: E402
from typeD_data import base_corner_D, d_ring_sets  # noqa: E402
from typeD_stage2 import b_character, d_traces, name, parse, signed_perm  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
RESULT = OUT / "typeD3.json"


def save(section, payload):
    d = json.loads(RESULT.read_text()) if RESULT.exists() else {}
    d[section] = payload
    RESULT.write_text(json.dumps(d, indent=1, default=str))


def n_of(p):
    return sum(i * x for i, x in enumerate(p))


def b_val(lam, mu):
    return 2 * n_of(lam) + 2 * n_of(mu) + sum(mu)


def candidates(nu):
    out = []

    def rec(i, lam, mu):
        if i == len(nu):
            out.append((tuple(x for x in lam if x), tuple(x for x in mu if x)))
            return
        for a in range(nu[i] + 1):
            b = nu[i] - a
            if lam and (a > lam[-1] or b > mu[-1]):
                continue
            rec(i + 1, lam + [a], mu + [b])

    rec(0, [], [])
    return out


def rule(nu):
    n = sum(nu)
    B = 2 * n_of(nu) + n // 2
    cands = [(c, b_val(*c)) for c in candidates(nu)]
    ok = [(c, b) for c, b in cands if b <= B]
    best = max(b for _, b in ok)
    return B, best, sorted(c for c, b in ok if b == best)


def nu_of(cons):
    x0 = base_corner_D(cons)
    from collections import Counter
    return tuple(sorted(Counter(abs(v) for v in x0).values(), reverse=True))


def size_Y(cons):
    x0 = base_corner_D(cons)
    return len(set(itertools.permutations([abs(v) for v in x0])))


def rows_source(n):
    if n <= 8:
        g = json.loads((OUT / "exotic_springer.json").read_text())[f"B{n}"]
        return g["charnames"], g["graded"]
    g = json.loads((OUT / "exotic_rows_all9.json").read_text())[f"B{n}"]
    names = [name(tuple(p[0]), tuple(p[1])) for p in g["params"]]
    return names, g["graded"]


def odd() -> None:
    t0 = time.time()
    res = []
    plan = [(3, 0, 10 ** 9, "T1"), (5, 0, 10 ** 9, "T1"), (7, 0, 210, "T1"), (7, 210, 840, "T2"), (9, 0, 504, "T2")]
    cache = {}
    for n, lo, hi, test in plan:
        if n not in cache:
            cache[n] = rows_source(n)
        names, graded = cache[n]
        for cons in d_ring_sets(n):
            sy = size_Y(cons)
            if not (lo < sy <= hi):
                continue
            nu = nu_of(cons)
            B, best, M = rule(nu)
            _, nY, ch = b_character(cons)
            top = max(len(trim(v)) - 1 for v in ch.values() if trim(v))
            top_piece = {k: trim(v)[top] for k, v in ch.items() if len(trim(v)) - 1 == top}
            pred_top = {name(*xi): 1 for xi in M}
            h1a = top == best and top_piece == pred_top
            matches = [names[i] for i in range(len(names))
                       if all(trim(graded[i][j]) == trim(ch.get(nm, [])) for j, nm in enumerate(names))]
            h1b = (matches == [name(*M[0])]) if len(M) == 1 else (matches == [])
            res.append({"test": test, "construction": cons, "nu": nu, "Y": nY, "B": B, "best_b": best,
                        "M": [name(*xi) for xi in M], "top_degree": top, "top_piece": top_piece, "H1a": h1a,
                        "matches": matches, "H1b": h1b})
            print(f"{test} {cons} nu={nu} |Y|={nY}: M={[name(*xi) for xi in M]} b={best} (B={B}); top {top} {top_piece}; "
                  f"matches {matches}: H1a {h1a} H1b {h1b} [{time.time() - t0:.0f}s]", flush=True)
    summ = {}
    for t in ("T1", "T2"):
        rows = [r for r in res if r["test"] == t]
        summ[t] = {"ring_sets": len(rows), "H1a": sum(r["H1a"] for r in rows), "H1b": sum(r["H1b"] for r in rows),
                   "held": bool(rows) and all(r["H1a"] and r["H1b"] for r in rows)}
    print("summary", summ, flush=True)
    save("odd", {"summary": summ, "rows": res, "seconds": round(time.time() - t0)})


def elements_for(n):
    from exotic_characters import class_matrix
    src = json.loads((OUT / ("exotic_classes.json" if n <= 6 else "exotic_classes_78.json")).read_text())[f"B{n}"]
    tau = np.eye(n)
    tau[n - 1, n - 1] = -1
    elems, meta = [], []
    for ci, nm in enumerate(src["classnames"]):
        Mx = class_matrix(nm, n)
        if round(np.prod([Mx[i, np.nonzero(Mx[i])[0][0]] for i in range(n)])) != 1:
            continue
        for which, Mg in (("g", Mx), ("tgt", tau @ Mx @ tau)):
            elems.append(signed_perm(Mg))
            meta.append((ci, which, nm))
    return src, elems, meta


def swap(xi):
    return (xi[1], xi[0])


def even() -> None:
    t0 = time.time()
    res = []
    plan = [(4, 10 ** 9, "T3"), (6, 10 ** 9, "T3"), (8, 420, "T4")]
    for n, hi, test in plan:
        C, elems, meta = elements_for(n)
        names = C["charnames"]
        ex_names, graded = rows_source(n)
        assert ex_names == names, "character orders differ"
        ident = next(i for i, (ci, w, nm) in enumerate(meta) if nm == "1" * n + "." and w == "g")
        for cons in d_ring_sets(n):
            sy = size_Y(cons)
            if sy > hi:
                continue
            nu = nu_of(cons)
            B, best, M = rule(nu)
            _, nY, traces, mixing = d_traces(cons, elems)
            D = max((max(t) for t in traces if t), default=0)
            mult = {}
            for d in range(D + 1):
                for j, nm in enumerate(names):
                    s = sum(t.get(d, 0) * C["irr"][j][ci] / C["centralizers"][ci] for (ci, w, _), t in zip(meta, traces))
                    m = round(s)
                    assert abs(s - m) < 1e-6 and m >= 0, (cons, d, nm, s)
                    if m:
                        v = mult.setdefault(nm, [])
                        v.extend([0] * (d + 1 - len(v)))
                        v[d] += m
            matches = []
            for i in range(len(names)):
                ok = True
                for j, nm in enumerate(names):
                    a, b = parse(nm)
                    jj = names.index(name(b, a))
                    pred = [0] * max(len(graded[i][j]), len(graded[i][jj]), 1)
                    for e, v in enumerate(graded[i][j]):
                        pred[e] += v
                    for e, v in enumerate(graded[i][jj]):
                        pred[e] += v
                    if trim(pred) != trim(mult.get(nm, [])):
                        ok = False
                        break
                if ok:
                    matches.append(names[i])
            Mn = [name(*xi) for xi in M]
            one_class = all(xi in (M[0], swap(M[0])) for xi in M) and M[0] != swap(M[0])
            h2 = (bool(set(matches) & set(Mn))) if one_class else (matches == [])
            very_even = all(p % 2 == 0 for p in nu)
            row = {"test": test, "construction": cons, "nu": nu, "Y": nY, "B": B, "best_b": best, "M": Mn,
                   "one_swap_class": one_class, "matches": matches, "H2": h2, "very_even": very_even, "mixing": bool(mixing)}
            if very_even:
                dims = traces[ident]
                top = max(dims)
                alpha = M[0][0]
                f = character(alpha, (1,) * sum(alpha)) if alpha else 1
                half = math.comb(n, n // 2) * f * f // 2
                asym = []
                for i in range(0, len(meta), 2):
                    if traces[i] != traces[i + 1]:
                        asym.append(meta[i][2])
                row.update({"self_swap_M": len(M) == 1 and M[0] == swap(M[0]), "top_degree": top, "top_dim": dims[top],
                            "predicted_top_dim": half, "tau_asymmetric_classes": asym,
                            "H3": len(M) == 1 and M[0] == swap(M[0]) and top == best and dims[top] == half and bool(asym)})
            res.append(row)
            extra = (f"; very even: top {row['top_degree']} dim {row['top_dim']} (pred {row['predicted_top_dim']}), "
                     f"tau-asym {len(row['tau_asymmetric_classes'])}: H3 {row['H3']}") if very_even else ""
            print(f"{test} {cons} nu={nu} |Y|={nY}: M={Mn} one class {one_class}; matches {matches}: H2 {h2}{extra} "
                  f"[{time.time() - t0:.0f}s]", flush=True)
    summ = {}
    for t in ("T3", "T4"):
        rows = [r for r in res if r["test"] == t]
        summ[t] = {"ring_sets": len(rows), "H2": sum(r["H2"] for r in rows), "held": bool(rows) and all(r["H2"] for r in rows)}
    ve = [r for r in res if r["very_even"]]
    summ["T5"] = {"ring_sets": len(ve), "H3": sum(r["H3"] for r in ve), "held": bool(ve) and all(r["H3"] for r in ve)}
    print("summary", summ, flush=True)
    save("even", {"summary": summ, "rows": res, "seconds": round(time.time() - t0)})


if __name__ == "__main__":
    {"odd": odd, "even": even}[sys.argv[1]]()
