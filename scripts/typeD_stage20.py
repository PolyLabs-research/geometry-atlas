"""Type D, stage 20 (docs/symmetry/typeD-20-predictions.md, registered at d15dd75): the first block.

  p1         Theorem D: the exotic row of the top orbit (nu; 0) equals t^{|beta|} sum g^{nu^}_{th;psi}(t^2) K~_{alpha,(nu_1,th)}(t^2)
             K~_{beta psi}(t^2), every nu with 3 <= n <= 11 (nu^ = nu without its first part; Hall polynomials g^{nu^} solved from
             the bottom rows, as Achar-Henderson's weights at v = 0).
  p2 A B     identity (E): sum over bitableaux T of content nu with all nu_1 ones in T' of s^{cc(T)} equals
             sum g^{nu^}_{th;psi}(s) K~_{alpha,(nu_1,th)}(s) K~_{beta psi}(s), every (alpha; beta), every nu with A <= n <= B.
  p34        stage 19's whole rule against the complete n = 11 table (P3), and Theorem C at n = 11 (P4: first-block orbits,
             ungraded).
The n = 11 table is data/symmetry/exotic_rows_all11.json (scripts/exotic_rows_modp.jl ... 11 6 allrows); its rows for n <= 10
are compared with exotic_rows_all10.json / all9 first.
Writes data/symmetry/typeD20.json (one section per mode / range).
Run: .venv/bin/python scripts/typeD_stage20.py p1 | p2 3 12 | p34
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import typeD_stage19_look as look  # noqa: E402
from exotic_proof_2 import padd, pmul, ptrim  # noqa: E402
from ladder3_data import charge, cocharge_kf, reading_word, ssyt  # noqa: E402
from typeD_stage14 import Table, load_tables, partitions, xi_list  # noqa: E402
from typeD_stage19 import run_nu  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
RES = OUT / "typeD20.json"


def save(section, payload):
    out = json.loads(RES.read_text()) if RES.exists() else {}
    out[section] = payload
    RES.write_text(json.dumps(out, indent=1))


def tables_to_11():
    tables, same = load_tables()
    assert all(same.values()), same
    all11 = json.loads((OUT / "exotic_rows_all11.json").read_text())
    agree = {}
    for n in range(3, 11):
        a = all11[f"B{n}"]
        t = tables[n]
        agree[n] = ([(tuple(p[0]), tuple(p[1])) for p in a["params"]] == t.params and
                    all([list(map(int, x)) for x in ra] == [list(map(int, x)) for x in rb]
                        for ra, rb in zip(a["graded"], t.graded)))
    tables[11] = Table(all11["B11"])
    return tables, agree


def hall_polys(nuhat, tables):
    """{(theta, psi): coefficients in s} for the module of type nuhat (Hall polynomials g^{nuhat}_{theta psi})."""
    m = sum(nuhat)
    small = {(): {((), ()): [1]},
             (1,): {((1,), ()): [1], ((), (1,)): [1]},
             (2,): {((2,), ()): [1], ((1,), (1,)): [1], ((), (2,)): [1]},
             (1, 1): {((1, 1), ()): [1], ((1,), (1,)): [1, 1], ((), (1, 1)): [1]}}
    if m <= 2:
        return small[tuple(nuhat)]
    return look.solve_g(tables[m].row(((), tuple(nuhat))), m)


@lru_cache(maxsize=None)
def kt(lam, mu):
    return ptrim(list(cocharge_kf(tuple(lam), tuple(mu)))) if sum(lam) == sum(mu) else []


def top_side(nu, tables):
    """{(alpha, beta): coefficients in s} of sum g^{nu^}(s) K~_{alpha,(nu_1,th)}(s) K~_{beta psi}(s)."""
    nu1, nuhat = nu[0], tuple(nu[1:])
    out = defaultdict(list)
    for (th, ps), g in hall_polys(nuhat, tables).items():
        theta = (nu1,) + tuple(th)
        for al in partitions(sum(theta)):
            ka = kt(al, theta)
            if not ka:
                continue
            gk = pmul(g, ka)
            for be in (partitions(sum(ps)) if sum(ps) else [()]):
                kb = kt(be, ps) if ps else [1]
                if kb:
                    out[(al, be)] = padd(out[(al, be)], pmul(gk, kb))
    return {k: ptrim(v) for k, v in out.items() if any(v)}


def p1() -> None:
    t0 = time.time()
    tables, agree = tables_to_11()
    res = {"rows_n_le_10_equal_all10": all(agree.values())}
    tal = Counter()
    bad = []
    for n in range(3, 12):
        for nu in partitions(n):
            pred = {}
            for (al, be), poly in top_side(nu, tables).items():
                for e, c in enumerate(poly):
                    if c:
                        pred[((al, be), sum(be) + 2 * e)] = c
            row = tables[n].row((tuple(nu), ()))
            keys = set(pred) | set(row)
            ok = sum(1 for k in keys if pred.get(k, 0) == row.get(k, 0))
            tal["entries"] += len(keys)
            tal["ok"] += ok
            tal["nu"] += 1
            tal["nu_ok"] += ok == len(keys)
            if ok != len(keys) and len(bad) < 10:
                bad.append({"nu": nu, "diff": [[str(k), row.get(k, 0), pred.get(k, 0)] for k in keys
                                               if pred.get(k, 0) != row.get(k, 0)][:6]})
        print(f"P1 n={n}: {tal['ok']}/{tal['entries']} entries, {tal['nu_ok']}/{tal['nu']} nu", flush=True)
    res.update(dict(tal))
    res["held"] = tal["ok"] == tal["entries"]
    res["bad"] = bad
    res["seconds"] = round(time.time() - t0, 1)
    save("P1", res)
    print(json.dumps(res, indent=1))


@lru_cache(maxsize=None)
def tabs_c(shape, content):
    """SSYT of the shape with a content that has no zero entries."""
    if not shape:
        return ((),)
    return tuple(tuple(tuple(r) for r in T) for T in ssyt(tuple(shape), tuple(content)))


def tabs_any(shape, a):
    nz = [i for i, x in enumerate(a) if x]
    if not shape:
        return [()] if not nz else []
    lab = [i + 1 for i in nz]
    return [tuple(tuple(lab[x - 1] for x in r) for r in T) for T in tabs_c(tuple(shape), tuple(a[i] for i in nz))]


def all_ones_outside(nu):
    """(alpha, beta, outside word, sign word) for every bitableau of content nu with all nu_1 ones in T'."""
    for rest in itertools.product(*[range(p + 1) for p in nu[1:]]):
        a = (nu[0],) + rest
        b = tuple(p - x for p, x in zip(nu, a))
        for al in partitions(sum(a)):
            TA = tabs_any(al, a)
            if not TA:
                continue
            for be in (partitions(sum(b)) if sum(b) else [()]):
                TB = tabs_any(be, b)
                for T1 in TA:
                    w1 = reading_word([list(r) for r in T1])
                    for T2 in TB:
                        yield al, be, w1, (reading_word([list(r) for r in T2]) if T2 else [])


class Bottoms11:
    """the n = 11 bottom rows (orbits (0; nu)) from exotic_rows_b11_sel.json (same Lusztig-Shoji computation, selrows mode)."""

    def __init__(self, d):
        self.params = [(tuple(q[0]), tuple(q[1])) for q in d["params"]]
        self.rows = d["rows"]

    def row(self, xi):
        lam, mu = xi
        assert not lam, xi
        out = {}
        for j, coeffs in enumerate(self.rows[",".join(map(str, mu))]):
            for deg, c in enumerate(coeffs):
                if int(c):
                    out[(self.params[j], deg)] = int(c)
        return out


def p2(nmin, nmax) -> None:
    tables, _ = load_tables()
    path11 = OUT / "exotic_rows_all11.json"
    if nmax >= 12:   # bottoms of size 11 for the Hall polynomials: the complete table if it exists, else the n = 11 selection
        try:
            tables[11] = Table(json.loads(path11.read_text())["B11"])
        except (FileNotFoundError, KeyError, json.JSONDecodeError):
            tables[11] = Bottoms11(json.loads((OUT / "exotic_rows_b11_sel.json").read_text())["B11"])
        print("n = 11 bottoms from", type(tables[11]).__name__, flush=True)
    for n in range(nmin, nmax + 1):
        t0 = time.time()
        tal = Counter()
        bad = []
        for nu in partitions(n):
            nn = look.n_of(nu)
            left = defaultdict(Counter)
            for al, be, w1, w2 in all_ones_outside(nu):
                left[(al, be)][nn - charge(w1 + w2)] += 1
            right = top_side(nu, tables)
            labels = set(left) | set(right)
            for lab in labels:
                L = left.get(lab, Counter())
                lp = ptrim([L.get(e, 0) for e in range(max(L, default=-1) + 1)])
                ok = lp == right.get(lab, [])
                tal["labels"] += 1
                tal["ok"] += ok
                if not ok and len(bad) < 10:
                    bad.append({"nu": nu, "label": [list(lab[0]), list(lab[1])], "left": lp, "right": right.get(lab, [])})
            tal["copies"] += sum(sum(c.values()) for c in left.values())
            tal["nu"] += 1
            tabs_c.cache_clear()
        res = {**dict(tal), "held": tal["ok"] == tal["labels"], "bad": bad, "seconds": round(time.time() - t0, 1)}
        save(f"P2_n{n}", res)
        print(f"P2 n={n}: {tal['ok']}/{tal['labels']} labels, {tal['copies']} copies [{res['seconds']} s]", flush=True)


def p34() -> None:
    t0 = time.time()
    tables, agree = tables_to_11()
    tal = Counter()
    by_where = defaultdict(Counter)
    fails = []
    for nu in partitions(11):
        orbits, l2, later, nlev = run_nu(nu, tables[11])
        tal["L2_checks"] += l2[True] + l2[False]
        tal["L2_held"] += l2[True]
        for o in orbits:
            good = o["ok"] == o["cases"]
            tal["entries"] += o["cases"]
            tal["ok"] += o["ok"]
            tal["orbits"] += 1
            tal["orbits_ok"] += good
            by_where[o["where"]]["orbits"] += 1
            by_where[o["where"]]["ok"] += good
            if o["where"] == "first block":
                tal["P4_orbits"] += 1
                tal["P4_held"] += bool(o["L3"])
            if not good and len(fails) < 20:
                fails.append({"nu": nu, "xi": [list(o["xi"][0]), list(o["xi"][1])], "where": o["where"], "bad": str(o["bad"])})
        look.tabs.cache_clear()
        print(f"P3 nu={nu}: {tal['orbits_ok']}/{tal['orbits']} orbits so far [{time.time() - t0:.0f} s]", flush=True)
    res = {"rows_n_le_10_equal_all10": all(agree.values()), **dict(tal),
           "P3_held": tal["ok"] == tal["entries"], "P4_all": tal["P4_held"] == tal["P4_orbits"],
           "by_where": {k: dict(v) for k, v in by_where.items()}, "fails": fails, "seconds": round(time.time() - t0, 1)}
    save("P3_P4", res)
    print(json.dumps({k: v for k, v in res.items() if k != "fails"}, indent=1))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "p1":
        p1()
    elif mode == "p2":
        p2(int(sys.argv[2]), int(sys.argv[3]))
    elif mode == "p34":
        p34()
