"""Type D, stage 13 (docs/symmetry/typeD-13-predictions.md): the swap twist for two-row nu.

Y1: Lemma 2's closed form of the level against stage 10's computed levels (36 nu, n <= 12).
Y2: the twist on stage 10's computed data: L* = (beta; alpha) in degree deg L + |lambda'| - |mu'| is a computed label with level xi*.
Y3: the combinatorics for every two-row nu with b >= 1 and n <= 40, independent of the closed forms: Littlewood-Richardson
    numbers from products of two-variable Schur polynomials (bialternant), levels by search over Xi(nu) with stage 12's three
    inequalities; (i) LR numbers vs Lemma 1, (ii) closed-form level, (iii) the twist, (iv) corollaries (a)-(d).
Y4: corollaries (a)-(d) on stage 10's computed levels.
C1: control: the map without the twist, on stage 10's data.
Writes data/symmetry/typeD13.json.
Run: .venv/bin/python scripts/typeD_stage13.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from typeD_stage3 import candidates, rule  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
NMAX = 40


def pad(p, L=2):
    p = tuple(p)
    assert len(p) <= L, p
    return p + (0,) * (L - len(p))


def f2(p):
    """Number of standard tableaux of a partition with at most two rows."""
    p1, p2 = pad(p)
    return math.comb(p1 + p2, p2) - (math.comb(p1 + p2, p2 - 1) if p2 >= 1 else 0)


def dim_label(al, be):
    n = sum(al) + sum(be)
    return math.comb(n, sum(al)) * f2(al) * f2(be)


def closed_level(nu, al, be, e):
    """Lemma 2: lambda' of the level, (min(alpha1, a - beta2) - u, min(alpha1, b - beta2) - u)."""
    a, b = nu
    u = e - al[1] - be[1]
    return (min(al[0], a - be[1]) - u, min(al[0], b - be[1]) - u)


def lemma1(al, be, e):
    u = e - al[1] - be[1]
    return 0 <= u <= min(al[0] - al[1], be[0] - be[1])


def strip(nu):
    a, b = nu
    return [(x, y) for y in range(b + 1) for x in range(y, y + a - b + 1)]


def two_row_parts(k):
    return [(k - j, j) for j in range(k // 2 + 1)]


def schur2(p):
    """s_(p1,p2)(x, 1) = x^p2 (1 + x + ... + x^(p1-p2)), as a coefficient array."""
    p1, p2 = p
    arr = np.zeros(p1 + 1, dtype=np.int64)
    arr[p2:p1 + 1] = 1
    return arr


def lr_two_variable(al, be, n):
    """c^{(n-e,e)}_{al,be} for e = 0..n//2, from (x - y) s_al s_be: the coefficient of x^{n-e+1} y^e."""
    f = np.convolve(schur2(al), schur2(be))

    def F(i):
        return int(f[i]) if 0 <= i < len(f) else 0

    return [F(n - e) - F(n - e + 1) for e in range(n // 2 + 1)]


def expected_top(nu):
    a, b = nu
    n = a + b
    return {(n - m - r, r, m, 0, r) for r in range(b + 1) for m in range(b - r + 1)}


def expected_bottom(nu):
    a, b = nu
    n = a + b
    return {(m, 0, n - m - r, r, r + m) for r in range(b + 1) for m in range(b - r + 1)}


def M_of(nu):
    return [pad(c[0]) for c in rule(nu)[2]]


def corollaries(nu, level):
    """level: {(al1, al2, be1, be2, e): (X, Y)}. Returns dict of corollary (a)-(d) verdicts for this nu."""
    a, b = nu
    n = a + b
    out = {}
    by_level = defaultdict(list)
    for (a1, a2, b1, b2, e), lv in level.items():
        by_level[lv].append((a1, a2, b1, b2))
    out["a"] = all(len(v) == len(set(v)) for v in by_level.values())
    top = {k for k, lv in level.items() if lv == (a, b)}
    bot = {k for k, lv in level.items() if lv == (0, 0)}
    out["b"] = top == expected_top(nu) and bot == expected_bottom(nu)
    dtop = sum(dim_label(k[0:2], k[2:4]) for k in top)
    dbot = sum(dim_label(k[0:2], k[2:4]) for k in bot)
    out["c"] = dtop == dbot == 2 ** b * math.comb(n, b)
    total = sum(dim_label(k[0:2], k[2:4]) for k in level)
    out["bottom_dim_ok"] = total == 2 ** n * math.comb(n, b)
    if n % 2 == 1:
        M = M_of(nu)
        out["M"] = M
        half = sum(dim_label(k[0:2], k[2:4]) for k, (X, Y) in level.items() if any(X >= mx and Y >= my for mx, my in M))
        out["d"] = half * 2 == total and half == 2 ** (n - 1) * math.comb(n, b)
        out["M_is_floor_half"] = all(n - mx - my == n // 2 for mx, my in M)
    return out


def stage10():
    d = json.loads((OUT / "typeD10.json").read_text())["per_nu"]
    res = {"Y1": {"labels": 0, "agree": 0, "failures": []},
           "Y2": {"labels": 0, "ok": 0, "failures": []},
           "Y4": {"nu": 0, "a": 0, "b": 0, "c": 0, "odd_nu": 0, "d": 0, "failures": []},
           "C1": {"nu": 0, "nu_failed": 0, "labels_failed": 0},
           "sanity": {"degree_mismatch": 0, "strip_mismatch": []}}
    for tag, r in d.items():
        nu = tuple(r["nu"])
        a, b = nu
        n = a + b
        if {pad(c[0]) for c in candidates(nu)} != set(strip(nu)):
            res["sanity"]["strip_mismatch"].append(nu)
        index = {}
        level = {}
        for lab in r["labels"]:
            al, be, e = pad(lab["alpha"]), pad(lab["beta"]), lab["k"]
            if lab["degree"] != sum(be) + 2 * e:
                res["sanity"]["degree_mismatch"] += 1
            lam, mu = pad(lab["level"][0]), pad(lab["level"][1])
            index[(al, be, lab["degree"])] = (lam, mu)
            level[al + be + (e,)] = lam
            # Y1
            res["Y1"]["labels"] += 1
            if closed_level(nu, al, be, e) == lam:
                res["Y1"]["agree"] += 1
            elif len(res["Y1"]["failures"]) < 20:
                res["Y1"]["failures"].append({"nu": nu, "alpha": al, "beta": be, "e": e, "computed": lam,
                                              "closed": closed_level(nu, al, be, e)})
        # Y2 and C1
        c1_fail = 0
        for (al, be, deg), (lam, mu) in index.items():
            shift = sum(lam) - sum(mu)
            res["Y2"]["labels"] += 1
            tgt = index.get((be, al, deg + shift))
            if tgt is not None and tgt == (mu, lam):
                res["Y2"]["ok"] += 1
            elif len(res["Y2"]["failures"]) < 20:
                res["Y2"]["failures"].append({"nu": nu, "alpha": al, "beta": be, "degree": deg, "level": (lam, mu),
                                              "target_level": tgt})
            ctl = index.get((al, be, deg + shift))
            if not (ctl is not None and ctl == (mu, lam)):
                c1_fail += 1
        res["C1"]["nu"] += 1
        res["C1"]["labels_failed"] += c1_fail
        if c1_fail:
            res["C1"]["nu_failed"] += 1
        # Y4
        cor = corollaries(nu, level)
        res["Y4"]["nu"] += 1
        for key in ("a", "b", "c"):
            res["Y4"][key] += int(cor[key])
        if n % 2 == 1:
            res["Y4"]["odd_nu"] += 1
            res["Y4"]["d"] += int(cor["d"])
        bad = [k for k in ("a", "b", "c", "d", "bottom_dim_ok", "M_is_floor_half") if k in cor and not cor[k]]
        if bad:
            res["Y4"]["failures"].append({"nu": nu, "failed": bad})
    res["Y1"]["held"] = res["Y1"]["labels"] == 3563 and res["Y1"]["agree"] == res["Y1"]["labels"]
    res["Y2"]["held"] = res["Y2"]["labels"] == 3563 and res["Y2"]["ok"] == res["Y2"]["labels"]
    y4 = res["Y4"]
    y4["held"] = y4["nu"] == 36 and y4["a"] == y4["b"] == y4["c"] == 36 and y4["odd_nu"] == 15 and y4["d"] == 15 and not y4["failures"]
    res["C1"]["held"] = res["C1"]["nu"] == 36 and res["C1"]["nu_failed"] == 36
    return res


def y3():
    res = {"nmax": NMAX, "nu": 0, "labels": 0, "lr_pairs": 0, "lr_values": 0,
           "fail_i": [], "fail_ii": [], "fail_iii": [], "fail_iv": [], "per_n": {}}
    for n in range(2, NMAX + 1):
        t0 = time.time()
        # (i) LR numbers per e, from two-variable Schur products, against Lemma 1
        lr = defaultdict(list)  # e -> [(al, be)]
        for k in range(n + 1):
            for al in two_row_parts(k):
                for be in two_row_parts(n - k):
                    res["lr_pairs"] += 1
                    cs = lr_two_variable(al, be, n)
                    for e, c in enumerate(cs):
                        res["lr_values"] += 1
                        if c not in (0, 1) or (c == 1) != lemma1(al, be, e):
                            if len(res["fail_i"]) < 20:
                                res["fail_i"].append({"n": n, "alpha": al, "beta": be, "e": e, "c": c})
                        if c == 1:
                            lr[e].append((al, be))
        n_labels = 0
        for b in range(1, n // 2 + 1):
            a = n - b
            nu = (a, b)
            labs = [al + be + (e,) for e in range(b + 1) for (al, be) in lr[e]]
            L = np.array(labs, dtype=np.int64)
            P = np.array(strip(nu), dtype=np.int64)
            x, y = P[:, 0][None, :], P[:, 1][None, :]
            al1, al2, be1, be2, ee = (L[:, i][:, None] for i in range(5))
            t = b - ee
            mem = ((b - y) >= be2) & (y <= al2 + t) & ((a - x) >= (be1 - t))
            has = mem.any(axis=1)
            X = np.where(mem, x, -1).max(axis=1)
            Y = np.where(mem, y, -1).max(axis=1)
            t1 = t[:, 0]
            in_strip = (Y >= 0) & (Y <= b) & (X >= Y) & (X <= Y + a - b)
            is_member = (b - Y >= be2[:, 0]) & (Y <= al2[:, 0] + t1) & (a - X >= be1[:, 0] - t1)
            ok = has & in_strip & is_member
            level = {}
            for i, lab in enumerate(labs):
                if not ok[i]:
                    if len(res["fail_ii"]) < 20:
                        res["fail_ii"].append({"nu": nu, "label": lab, "why": "no level"})
                    continue
                lv = (int(X[i]), int(Y[i]))
                level[lab] = lv
                if closed_level(nu, lab[0:2], lab[2:4], lab[4]) != lv and len(res["fail_ii"]) < 20:
                    res["fail_ii"].append({"nu": nu, "label": lab, "search": lv,
                                           "closed": closed_level(nu, lab[0:2], lab[2:4], lab[4])})
            # (iii) the twist
            for lab, (XX, YY) in level.items():
                a1, a2, b1, b2, e = lab
                es = e + XX + YY - (a1 + a2)
                star = (b1, b2, a1, a2, es)
                why = None
                if star not in level:
                    why = "L* not a label"
                else:
                    Xs, Ys = level[star]
                    if (Xs, Ys) != (a - XX, b - YY):
                        why = "level of L* is not xi*"
                    elif es + Xs + Ys - (b1 + b2) != e:
                        why = "L** != L"
                    elif (a1 + a2 + 2 * es) - (b1 + b2 + 2 * e) != 2 * (XX + YY) - n:
                        why = "degree shift"
                if why and len(res["fail_iii"]) < 20:
                    res["fail_iii"].append({"nu": nu, "label": lab, "why": why})
            # (iv) corollaries
            cor = corollaries(nu, level)
            bad = [k for k in ("a", "b", "c", "d", "bottom_dim_ok", "M_is_floor_half") if k in cor and not cor[k]]
            if bad and len(res["fail_iv"]) < 20:
                res["fail_iv"].append({"nu": nu, "failed": bad})
            res["nu"] += 1
            res["labels"] += len(labs)
            n_labels += len(labs)
        res["per_n"][n] = {"labels": n_labels, "seconds": round(time.time() - t0, 2)}
        print(f"Y3 n={n}: {n_labels} labels, {time.time() - t0:.1f} s", flush=True)
    res["held"] = not (res["fail_i"] or res["fail_ii"] or res["fail_iii"] or res["fail_iv"])
    return res


def main() -> None:
    t0 = time.time()
    s10 = stage10()
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "failures"} for k, v in s10.items()}, indent=1), flush=True)
    r3 = y3()
    out = {"Y1": s10["Y1"], "Y2": s10["Y2"], "Y3": r3, "Y4": s10["Y4"], "C1": s10["C1"], "sanity": s10["sanity"],
           "seconds": round(time.time() - t0, 1)}
    (OUT / "typeD13.json").write_text(json.dumps(out, indent=1))
    summary = {k: {kk: vv for kk, vv in v.items() if kk not in ("failures", "per_n")} if isinstance(v, dict) else v
               for k, v in out.items()}
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
