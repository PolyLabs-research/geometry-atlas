"""Type D, stage 14 (docs/symmetry/typeD-14-predictions.md): beyond two rows, how Shoji's modules cut repeated labels.

E1: on stage 8's 45 nu (3 <= n <= 8, |Y| <= 420), the computed pieces sum to the bottom: sum_xi ch G_xi = ch H^(0;nu).
E2: there, each computed ch G_xi equals the Moebius sum g(xi) = sum_{eta >= xi} mu(xi, eta) row(eta) of exotic rows.
E3-E5: on every partition nu of n, 3 <= n <= 10: g(xi) >= 0; the swap twist g(xi*) = q^{|lam'|-|mu'|} eps x g(xi); every g(xi) has
       coefficients <= 1 exactly when nu has at most two rows or nu = (a, 1, 1).
Reads R1-R3: repeated labels of the bottom, the levels of their copies, distinct / comparable levels.
Rows: data/symmetry/exotic_rows_all9.json (n <= 9) and exotic_rows_all10.json (n = 10; its n <= 9 rows are compared with all9).
Writes data/symmetry/typeD14.json.
Run: .venv/bin/python scripts/typeD_stage14.py
"""

from __future__ import annotations

import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from typeD_stage3 import candidates  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - first, first):
            yield (first,) + rest


def nm(lam, mu):
    return ",".join(map(str, lam)) + "|" + ",".join(map(str, mu))


def parse8(s):
    """stage 8's names 'ab.cd' (single-digit parts, n <= 8) -> ((a, b), (c, d))."""
    a, b = s.split(".")
    return tuple(int(c) for c in a), tuple(int(c) for c in b)


class Table:
    """Exotic rows of B_n: row(xi) = {(chi, d): coefficient}, chi and xi as (lam, mu) tuples."""

    def __init__(self, g):
        self.params = [(tuple(p[0]), tuple(p[1])) for p in g["params"]]
        self.index = {p: i for i, p in enumerate(self.params)}
        self.graded = g["graded"]
        self._rows = {}

    def row(self, xi):
        if xi not in self._rows:
            i = self.index[xi]
            out = {}
            for j, coeffs in enumerate(self.graded[i]):
                for d, c in enumerate(coeffs):
                    if c:
                        out[(self.params[j], d)] = c
            self._rows[xi] = out
        return self._rows[xi]


def load_tables():
    all9 = json.loads((OUT / "exotic_rows_all9.json").read_text())
    all10 = json.loads((OUT / "exotic_rows_all10.json").read_text())
    same = {}
    for n in range(3, 10):
        a, b = all9[f"B{n}"], all10[f"B{n}"]
        same[n] = (a["params"] == b["params"] and
                   all([list(map(int, x)) for x in ra] == [list(map(int, x)) for x in rb]
                       for ra, rb in zip(a["graded"], b["graded"])))
    tables = {n: Table(all9[f"B{n}"]) for n in range(3, 10)}
    tables[10] = Table(all10["B10"])
    return tables, same


def xi_list(nu):
    return [(tuple(l), tuple(m)) for l, m in candidates(nu)]


def le(nu, x, y):
    L = len(nu)
    px = tuple(x[0]) + (0,) * (L - len(x[0]))
    py = tuple(y[0]) + (0,) * (L - len(y[0]))
    return all(a <= b for a, b in zip(px, py))


def moebius(nu, X):
    """mu[(x, y)] for x <= y in Xi(nu)."""
    up = {x: [y for y in X if le(nu, x, y)] for x in X}
    mu = {}
    for x in X:
        ys = sorted(up[x], key=lambda y: sum(y[0]))
        for y in ys:
            if y == x:
                mu[(x, y)] = 1
            else:
                mu[(x, y)] = -sum(mu[(x, z)] for z in ys if z != y and le(nu, z, y) and (x, z) in mu)
    return mu, up


def g_all(nu, table):
    X = xi_list(nu)
    mu, up = moebius(nu, X)
    g = {}
    for x in X:
        acc = defaultdict(int)
        for y in up[x]:
            m = mu[(x, y)]
            if m:
                for k, c in table.row(y).items():
                    acc[k] += m * c
        g[x] = {k: c for k, c in acc.items() if c}
    return X, g


def twist_ok(x, g):
    lam, mu = x
    s = sum(lam) - sum(mu)
    star = (mu, lam)
    want = {((b, a), d + s): c for ((a, b), d), c in g[x].items()}
    return g[star] == want


def is_chain(nu, xs):
    return all(le(nu, a, b) or le(nu, b, a) for i, a in enumerate(xs) for b in xs[i + 1:])


def levels_of_repeats(nu, pieces, bottom):
    """for every (label, degree) with multiplicity >= 2 in the bottom: the levels of its copies, from the pieces."""
    out = []
    for (chi, d), m in sorted(bottom.items(), key=lambda t: (t[0][1], t[0][0])):
        if m < 2:
            continue
        lv = Counter()
        for x, gx in pieces.items():
            c = gx.get((chi, d), 0)
            if c:
                lv[x] += c
        out.append({"label": nm(*chi), "degree": d, "m": m, "levels": {nm(*x): c for x, c in lv.items()},
                    "levels_total": sum(lv.values()), "distinct": all(c == 1 for c in lv.values()),
                    "chain": is_chain(nu, list(lv))})
    return out


def d8(tables):
    d = json.loads((OUT / "typeD8.json").read_text())["per_nu"]
    res = {"nu": 0, "orbits": 0, "E1_ok": 0, "E2_ok": 0, "E1_fail": [], "E2_fail": [], "repeats": {}}
    for key, r in d.items():
        nu = tuple(r["nu"])
        n = sum(nu)
        if n < 3:
            continue
        T = tables[n]
        res["nu"] += 1
        pieces = {}
        for oname, rec in r["pieces"].items():
            x = parse8(oname)
            ch = {}
            for lname, coeffs in rec["G"].items():
                chi = parse8(lname)
                for dd, c in enumerate(coeffs):
                    if c:
                        ch[(chi, dd)] = c
            pieces[x] = ch
        bottom = T.row(((), nu))
        total = defaultdict(int)
        for ch in pieces.values():
            for k, c in ch.items():
                total[k] += c
        total = {k: c for k, c in total.items() if c}
        if total == bottom:
            res["E1_ok"] += 1
        else:
            res["E1_fail"].append(nm(*((), nu)))
        X, g = g_all(nu, T)
        if set(X) != set(pieces):
            res["E2_fail"].append({"nu": nu, "why": "orbit sets differ"})
        for x in X:
            res["orbits"] += 1
            if pieces.get(x) == g[x]:
                res["E2_ok"] += 1
            elif len(res["E2_fail"]) < 20:
                res["E2_fail"].append({"nu": nu, "xi": nm(*x)})
        if len(nu) >= 3:
            res["repeats"][",".join(map(str, nu))] = levels_of_repeats(nu, pieces, bottom)
    res["E1_held"] = res["nu"] == 45 and res["E1_ok"] == 45
    res["E2_held"] = res["orbits"] == 333 and res["E2_ok"] == 333
    return res


def d10(tables):
    res = {"nu": 0, "orbits": 0, "E3_fail": [], "E4_fail": [], "E5_fail": [], "E3_ok": 0, "E4_ok": 0, "E5_ok": 0,
           "R1": {}, "R3": {"repeated": 0, "distinct": 0, "chain": 0, "copies": 0}, "repeats_examples": {}, "per_n": {}}
    for n in range(3, 11):
        T = tables[n]
        t0 = time.time()
        rep_nu = []
        for nu in partitions(n):
            X, g = g_all(nu, T)
            res["nu"] += 1
            res["orbits"] += len(X)
            neg = [nm(*x) for x in X if any(c < 0 for c in g[x].values())]
            if neg:
                res["E3_fail"].append({"nu": nu, "xi": neg[:5]})
            else:
                res["E3_ok"] += 1
            bad = [nm(*x) for x in X if not twist_ok(x, g)]
            if bad:
                res["E4_fail"].append({"nu": nu, "xi": bad[:5]})
            else:
                res["E4_ok"] += 1
            mf = all(c <= 1 for x in X for c in g[x].values())
            pred = len(nu) <= 2 or (len(nu) == 3 and nu[1] == 1 and nu[2] == 1)
            if mf == pred:
                res["E5_ok"] += 1
            else:
                res["E5_fail"].append({"nu": nu, "multiplicity_free": mf, "predicted": pred})
            bottom = T.row(((), nu))
            mx = max(bottom.values())
            nrep = sum(1 for c in bottom.values() if c >= 2)
            res["R1"][",".join(map(str, nu))] = {"labels": len(bottom), "repeated": nrep, "max_multiplicity": mx,
                                                 "orbits": len(X)}
            if nrep:
                rep_nu.append(nu)
                reps = levels_of_repeats(nu, g, bottom)
                for r in reps:
                    res["R3"]["repeated"] += 1
                    res["R3"]["copies"] += r["m"]
                    res["R3"]["distinct"] += int(r["distinct"])
                    res["R3"]["chain"] += int(r["chain"])
                if n <= 7:
                    res["repeats_examples"][",".join(map(str, nu))] = reps
        res["per_n"][n] = {"nu_with_repeats": [",".join(map(str, v)) for v in rep_nu], "seconds": round(time.time() - t0, 1)}
        print(f"n={n}: {sum(1 for _ in partitions(n))} nu, repeats in {len(rep_nu)}, {time.time() - t0:.1f} s", flush=True)
    res["E3_held"] = res["nu"] == 135 and res["E3_ok"] == 135
    res["E4_held"] = res["nu"] == 135 and res["E4_ok"] == 135
    res["E5_held"] = res["nu"] == 135 and res["E5_ok"] == 135
    return res


def main() -> None:
    t0 = time.time()
    tables, same = load_tables()
    print("all10 rows equal to all9 for n <= 9:", same, flush=True)
    r8 = d8(tables)
    print(json.dumps({k: v for k, v in r8.items() if k != "repeats"}, indent=1), flush=True)
    r10 = d10(tables)
    out = {"rows_all10_match_all9": same, "D8": r8, "D10": r10, "seconds": round(time.time() - t0, 1)}
    (OUT / "typeD14.json").write_text(json.dumps(out, indent=1))
    summ = {"D8": {k: v for k, v in r8.items() if k != "repeats"},
            "D10": {k: v for k, v in r10.items() if k not in ("R1", "repeats_examples", "per_n")},
            "seconds": out["seconds"]}
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
