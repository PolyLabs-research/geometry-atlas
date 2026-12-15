"""Type D, stage 19 (docs/symmetry/typeD-19-predictions.md, registered at 95fd1b4): one level for every copy.

Copies of the bottom = bitableaux T = (T'; T'') of shape (alpha; beta) and content nu; reading word w(T) = w(T') w(T''), rows from
the bottom row up; degree |beta| + 2(n(nu) - charge(w)). Heads: block 1 and every block j with nu_j < nu_{j-1}. N_j(T): apply
sigma_{j-1}, ..., sigma_1 (Lascoux-Schuetzenberger reflections) to w(T) and count the 1s among the first |alpha| letters.
xi^(j,d)_i = max(min(nu_i, nu_j) - d, 0). Level L(T) = componentwise max over heads j of xi^(j, nu_j - N_j(T)).
  L1: [H^xi : chi]_e = #{T of shape chi, degree e, L(T) >= xi}, every nu with 8 <= n <= 10 (the look's range n <= 7 re-run apart).
  L2: N_j(T) >= nu_j - d exactly when L(T) >= xi^(j,d), every head j, depth d, copy T (n = 8..10; look range apart).
  L3: one-part orbits (vector in block j, order h): sum_e [H^xi : chi]_e = #{T of shape chi with >= h letters j in T'}, 3 <= n <= 10.
Reads: R1 where stage 17's remainder sits (kind of nu x where the orbit's vector sits; shortfalls), R2 how often a later block
decides a copy's level.
Writes data/symmetry/typeD19.json.
Run: .venv/bin/python scripts/typeD_stage19.py [NMAX]
"""

from __future__ import annotations

import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import typeD_stage17 as s17  # noqa: E402
from ladder3_data import charge  # noqa: E402
from typeD_stage14 import load_tables, partitions, xi_list  # noqa: E402
from typeD_stage19_look import bitableaux, essential, ge, heads, n_of, sigma, xi_jd  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def N_of(w, nout, j):
    """N_j for a 0-based head j: sigma_j, ..., sigma_1 carry block j+1's letters (1-based letter j+1) down to 1."""
    for i in range(j, 0, -1):
        w = sigma(w, i)
    return sum(1 for a in w[:nout] if a == 1)


def where(nu, xi):
    E = essential(nu, xi)
    if not E:
        return "bottom", E
    if len(E) == 1:
        return ("first block" if E[0][0] == 0 else "one later block"), E
    return "several blocks", E


def run_nu(nu, tab):
    """returns per-orbit comparison for L1, L2 tallies, L3 per-orbit result, R2 stats."""
    nn, L, H = n_of(nu), len(nu), heads(nu)
    acc = Counter()                          # (chi, degree, level) -> copies
    acc3 = Counter()                         # (chi, j, letters j in T') -> copies
    l2 = Counter()
    later_decides = Counter()
    for al, be, w1, w2, a in bitableaux(nu):
        w = w1 + w2
        chi = (al, be)
        deg = sum(be) + 2 * (nn - charge(w))
        N = {0: a[0]}
        for j in H[1:]:
            N[j] = N_of(list(w), len(w1), j)
        lev = [0] * L
        for j in H:
            lev = [max(p, q) for p, q in zip(lev, xi_jd(nu, j, nu[j] - N[j]))]
        lev = tuple(lev)
        acc[(chi, deg, lev)] += 1
        for j in H:
            acc3[(chi, j, a[j])] += 1
            for d in range(nu[j] + 1):
                l2[(N[j] >= nu[j] - d) == ge(lev, xi_jd(nu, j, d))] += 1
        later_decides[lev != xi_jd(nu, 0, nu[0] - N[0])] += 1
    orbits = []
    for xi in xi_list(nu):
        row = tab.row(xi)
        pred = Counter()
        for (chi, deg, lev), c in acc.items():
            if ge(lev, xi[0]):
                pred[(chi, deg)] += c
        keys = set(pred) | set(row)
        bad = sorted((k, row.get(k, 0), pred.get(k, 0)) for k in keys if row.get(k, 0) != pred.get(k, 0))
        w_, E = where(nu, xi[0])
        l3 = None
        if len(E) == 1:
            j, h, _ = E[0]
            ung = Counter()
            for (chi, jj, aj), c in acc3.items():
                if jj == j and aj >= h:
                    ung[chi] += c
            ung_data = Counter()
            for (chi, d), m in row.items():
                ung_data[chi] += m
            l3 = dict(ung) == dict(ung_data)
        orbits.append({"xi": xi, "where": w_, "cases": len(keys), "ok": len(keys) - len(bad), "bad": bad[:6], "L3": l3})
    return orbits, l2, later_decides, len(set(lev for (_, _, lev) in acc))


def remainder(tables, nmax):
    """R1: stage 17's failures of min(m, R), by kind of nu and where the orbit's vector sits."""
    COL = s17.column_chars(tables)
    hc = {}

    def Hh(c, which, r):
        if (c, which, r) not in hc:
            hc[(c, which, r)] = s17.h(r, COL[c][which])
        return hc[(c, which, r)]

    table = defaultdict(lambda: {"cases": 0, "fail": 0, "shortfall": 0, "max_shortfall": 0})
    for n in range(3, nmax + 1):
        for nu in partitions(n):
            kd = s17.kind(nu)
            if kd == "proved":
                continue
            X = xi_list(nu)
            if len(X) < 2:
                continue
            bottom = tables[n].row(((), nu))
            cols = Counter(s17.conj(nu))
            for x in X:
                rB = Counter(s17.conj(x[1]))
                U = s17.ONE
                for c, m_c in cols.items():
                    phi = {}
                    for i in range(rB.get(c, 0) + 1):
                        phi = s17.add(phi, s17.mul(Hh(c, 0, i), Hh(c, 1, m_c - i)))
                    U = s17.mul(U, phi)
                R = s17.to_schur(U)
                row = tables[n].row(x)
                w_, _ = where(nu, x[0])
                for key, m in bottom.items():
                    true, r = row.get(key, 0), R.get(key, 0)
                    t = table[(kd, w_)]
                    t["cases"] += 1
                    if true != min(m, r):
                        t["fail"] += 1
                        t["shortfall"] += min(m, r) - true
                        t["max_shortfall"] = max(t["max_shortfall"], min(m, r) - true)
    return {f"{k[0]} | {k[1]}": v for k, v in sorted(table.items())}


def main() -> None:
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    t0 = time.time()
    tables, same = load_tables()
    assert all(same.values()), same
    res = {"L1": {"cases": 0, "ok": 0, "orbits": 0, "orbits_ok": 0, "nu": 0, "nu_ok": 0},
           "look_range": {"cases": 0, "ok": 0, "orbits": 0, "orbits_ok": 0, "nu": 0, "nu_ok": 0},
           "L2": {"checks": 0, "held": 0}, "L2_look_range": {"checks": 0, "held": 0},
           "L3": {"orbits": 0, "held": 0}}
    by_where = defaultdict(lambda: {"orbits": 0, "ok": 0})
    r2 = {"copies": 0, "level_from_later_block": 0, "distinct_levels": {}}
    fails = []
    for n in range(3, nmax + 1):
        tn = time.time()
        key1, key2 = ("L1", "L2") if n >= 8 else ("look_range", "L2_look_range")
        for nu in partitions(n):
            orbits, l2, later, nlev = run_nu(nu, tables[n])
            res[key2]["checks"] += l2[True] + l2[False]
            res[key2]["held"] += l2[True]
            r2["copies"] += later[True] + later[False]
            r2["level_from_later_block"] += later[True]
            r2["distinct_levels"][",".join(map(str, nu))] = nlev
            nu_ok = True
            for o in orbits:
                res[key1]["cases"] += o["cases"]
                res[key1]["ok"] += o["ok"]
                res[key1]["orbits"] += 1
                good = o["ok"] == o["cases"]
                res[key1]["orbits_ok"] += int(good)
                nu_ok &= good
                if n >= 8:
                    by_where[o["where"]]["orbits"] += 1
                    by_where[o["where"]]["ok"] += int(good)
                if not good and len(fails) < 40:
                    fails.append({"nu": nu, "xi": [list(o["xi"][0]), list(o["xi"][1])], "where": o["where"],
                                  "bad": [[[list(k[0][0]), list(k[0][1]), k[1]], t, p] for k, t, p in o["bad"]]})
                if o["L3"] is not None:
                    res["L3"]["orbits"] += 1
                    res["L3"]["held"] += int(o["L3"])
            res[key1]["nu"] += 1
            res[key1]["nu_ok"] += int(nu_ok)
        print(f"n={n}: L1/look {res[key1]['ok']}/{res[key1]['cases']} cases, {res[key1]['orbits_ok']}/{res[key1]['orbits']} orbits; "
              f"L2 {res[key2]['held']}/{res[key2]['checks']}; L3 {res['L3']['held']}/{res['L3']['orbits']} "
              f"[{time.time() - tn:.1f} s]", flush=True)
    for k in ("L1", "look_range"):
        res[k]["held"] = res[k]["cases"] > 0 and res[k]["ok"] == res[k]["cases"]
    for k in ("L2", "L2_look_range"):
        res[k]["all"] = res[k]["checks"] > 0 and res[k]["held"] == res[k]["checks"]
    res["L3"]["all"] = res["L3"]["held"] == res["L3"]["orbits"]
    t1 = time.time()
    R1 = remainder(tables, nmax)
    print(f"R1 [{time.time() - t1:.1f} s]", flush=True)
    out = {"checks": res, "L1_by_where": dict(by_where), "R1_remainder": R1, "R2": r2, "fails": fails,
           "seconds": round(time.time() - t0, 1)}
    name = "typeD19.json" if nmax == 10 else f"typeD19_n{nmax}.json"
    (OUT / name).write_text(json.dumps(out, indent=1))
    print(json.dumps({"checks": res, "L1_by_where": dict(by_where), "R1_remainder": R1,
                      "R2": {k: v for k, v in r2.items() if k != "distinct_levels"}}, indent=1))


if __name__ == "__main__":
    main()
