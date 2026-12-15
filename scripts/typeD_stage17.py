"""Type D, stage 17 (docs/symmetry/typeD-17-predictions.md): the general route count at the frontier.

R(chi; xi) = coefficient of s_alpha(X) s_beta(Y) q^d in prod over column lengths c of sum_{i <= r_B} h_i[F_Q,c] h_{r-i}[F_D,c],
F_D,c = ch Harm(D_c), F_Q,c = ch Harm(B_c) - F_D,c. Bi-symmetric functions are kept in the power-sum basis:
{(l, k, d): array[p(l), p(k)]} for p_rho(X) p_sigma(Y) q^d. G0/G1: [H^xi : chi] = min(m, R) (exotic rows); G2: [H^xi : chi] <= R.
Writes data/symmetry/typeD17.json.
Run: OMP_NUM_THREADS=1 .venv/bin/python scripts/typeD_stage17.py
"""

from __future__ import annotations

import json
import sys
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder3_data import partitions, z  # noqa: E402
from typeD_stage3 import candidates  # noqa: E402
from typeD_stage5 import closure_spaces  # noqa: E402
from typeD_stage8 import P, character  # noqa: E402
from typeD_stage10 import b_char  # noqa: E402
import typeD_stage14 as s14  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
NMAX = 10


def part(l):
    return [tuple(p) for p in partitions(l)] if l else [()]


PART = {l: part(l) for l in range(NMAX + 1)}
IDX = {l: {p: i for i, p in enumerate(PART[l])} for l in PART}
CT = {l: np.array([[character(a, r) if l else 1 for r in PART[l]] for a in PART[l]], dtype=float) for l in PART}
ZINV = {l: np.array([1.0 / z(r) if l else 1.0 for r in PART[l]]) for l in PART}


@lru_cache(maxsize=None)
def union_map(l1, l2):
    return np.array([[IDX[l1 + l2][tuple(sorted(a + b, reverse=True))] for b in PART[l2]] for a in PART[l1]], dtype=np.int64)


def add(F, G, s=1.0):
    out = {k: v.copy() for k, v in F.items()}
    for k, v in G.items():
        out[k] = out[k] + s * v if k in out else s * v
    return out


def mul(F, G):
    out = {}
    for (l1, k1, d1), A in F.items():
        for (l2, k2, d2), B in G.items():
            l, k = l1 + l2, k1 + k2
            if l > NMAX or k > NMAX:
                continue
            R = out.setdefault((l, k, d1 + d2), np.zeros((len(PART[l]), len(PART[k]))))
            T = np.einsum("ij,kl->ikjl", A, B)          # axes: X of A, X of B, Y of A, Y of B
            xi = np.broadcast_to(union_map(l1, l2)[:, :, None, None], T.shape)
            yi = np.broadcast_to(union_map(k1, k2)[None, None, :, :], T.shape)
            np.add.at(R, (xi, yi), T)
    return out


def pleth(F, m):
    out = {}
    for (l, k, d), A in F.items():
        L, K = m * l, m * k
        if L > NMAX or K > NMAX:
            continue
        R = out.setdefault((L, K, m * d), np.zeros((len(PART[L]), len(PART[K]))))
        ix = [IDX[L][tuple(m * x for x in r)] for r in PART[l]]
        iy = [IDX[K][tuple(m * x for x in r)] for r in PART[k]]
        R[np.ix_(ix, iy)] += A
    return out


ONE = {(0, 0, 0): np.ones((1, 1))}


def h(r, F):
    out = {}
    for tau in PART[r]:
        prod = ONE
        for t in tau:
            prod = mul(prod, pleth(F, t))
        out = add(out, prod, 1.0 / z(tau) if r else 1.0)
    return out if r else ONE


def from_schur(terms):
    out = {}
    for ((al, be), d), c in terms.items():
        l, k = sum(al), sum(be)
        vx = CT[l][IDX[l][tuple(al)]] * ZINV[l]
        vy = CT[k][IDX[k][tuple(be)]] * ZINV[k]
        R = out.setdefault((l, k, d), np.zeros((len(PART[l]), len(PART[k]))))
        R += c * np.outer(vx, vy)
    return out


def to_schur(F):
    out = {}
    for (l, k, d), A in F.items():
        C = CT[l] @ A @ CT[k].T
        for a, al in enumerate(PART[l]):
            for b, be in enumerate(PART[k]):
                v = C[a, b]
                r = round(v)
                assert abs(v - r) < 1e-6, (l, k, d, al, be, v)
                if r:
                    out[((al, be), d)] = r
    return out


def conj(p):
    return tuple(sum(1 for x in p if x > i) for i in range(p[0])) if p else ()


def sub_terms(F, G):
    out = dict(F)
    for k, v in G.items():
        out[k] = out.get(k, 0) - v
    assert all(v >= 0 for v in out.values()), "Harm(D_c) is not inside Harm(B_c)"
    return {k: v for k, v in out.items() if v}


def column_chars(tables):
    FB, FD = {}, {}
    FB[1] = {(((1,), ()), 0): 1, (((), (1,)), 1): 1}
    FD[1] = {(((1,), ()), 0): 1}
    FB[2] = b_char(closure_spaces(((), (1, 1)), 2, P), 2)
    FD[2] = b_char(closure_spaces(((1, 1), ()), 2, P), 2)
    for c in range(3, NMAX + 1):
        FB[c] = tables[c].row(((), (1,) * c))
        FD[c] = tables[c].row(((1,) * c, ()))
    out = {}
    for c in FB:
        out[c] = (from_schur(sub_terms(FB[c], FD[c])), from_schur(FD[c]))
    return out


def kind(nu):
    longs = [c for c in conj(nu) if c >= 2]
    if len(nu) <= 2 or (len(nu) == 3 and nu[1] == 1 and nu[2] == 1):
        return "proved"
    if len(longs) == 1:
        return "hook"
    return "distinct" if len(set(longs)) == len(longs) else "repeated"


def selftest():
    s = lambda al, be, d=0: from_schur({((al, be), d): 1})  # noqa: E731
    assert to_schur(mul(s((2,), ()), s((1,), ()))) == {(((3,), ()), 0): 1, (((2, 1), ()), 0): 1}
    assert to_schur(h(2, s((1,), ()))) == {(((2,), ()), 0): 1}
    assert to_schur(h(2, s((), (1,), 1))) == {(((), (2,)), 2): 1}
    assert to_schur(h(2, s((1, 1), ()))) == {(((2, 2), ()), 0): 1, (((1, 1, 1, 1), ()), 0): 1}


def main() -> None:
    t0 = time.time()
    selftest()
    tables, _ = s14.load_tables()
    COL = column_chars(tables)
    hcache = {}

    def H(c, which, r):
        key = (c, which, r)
        if key not in hcache:
            hcache[key] = h(r, COL[c][which])
        return hcache[key]

    res = {g: {"cases": 0, "ok": 0, "nu": 0, "nu_ok": 0} for g in ("G0", "G1", "G2")}
    by_kind = {k: {"cases": 0, "ok": 0, "nu": 0, "nu_ok": 0} for k in ("hook", "distinct", "repeated")}
    fails, per_nu = [], {}
    for n in range(3, NMAX + 1):
        tn = time.time()
        for nu in s14.partitions(n):
            X = [(tuple(l), tuple(m)) for l, m in candidates(nu)]
            if len(X) < 2:
                continue
            bottom = tables[n].row(((), nu))
            cols = Counter(conj(nu))
            kd = kind(nu)
            g = "G0" if kd == "proved" else "G1"
            ok_nu = ok2_nu = True
            cnt = okc = 0
            for x in X:
                rD, rB = Counter(conj(x[0])), Counter(conj(x[1]))
                U = ONE
                for c, m_c in cols.items():
                    phi = {}
                    for i in range(rB.get(c, 0) + 1):
                        phi = add(phi, mul(H(c, 0, i), H(c, 1, m_c - i)))
                    U = mul(U, phi)
                R = to_schur(U)
                row = tables[n].row(x)
                for key, m in bottom.items():
                    true, r = row.get(key, 0), R.get(key, 0)
                    cnt += 1
                    res["G2"]["cases"] += 1
                    if true <= r:
                        res["G2"]["ok"] += 1
                    else:
                        ok2_nu = False
                    if true == min(m, r):
                        okc += 1
                    else:
                        ok_nu = False
                        if len(fails) < 40:
                            fails.append({"nu": nu, "xi": [list(x[0]), list(x[1])], "alpha": key[0][0], "beta": key[0][1],
                                          "d": key[1], "m": m, "R": r, "true": true})
            for gg in (g,):
                res[gg]["cases"] += cnt
                res[gg]["ok"] += okc
                res[gg]["nu"] += 1
                res[gg]["nu_ok"] += int(ok_nu)
            res["G2"]["nu"] += 1
            res["G2"]["nu_ok"] += int(ok2_nu)
            if kd != "proved":
                by_kind[kd]["cases"] += cnt
                by_kind[kd]["ok"] += okc
                by_kind[kd]["nu"] += 1
                by_kind[kd]["nu_ok"] += int(ok_nu)
            per_nu[",".join(map(str, nu))] = {"kind": kd, "orbits": len(X), "cases": cnt, "agree": okc, "G2": ok2_nu}
        print(f"n={n}: G0 {res['G0']['ok']}/{res['G0']['cases']}, G1 {res['G1']['ok']}/{res['G1']['cases']}, "
              f"G2 {res['G2']['ok']}/{res['G2']['cases']} [{time.time() - tn:.1f} s]", flush=True)
    for gg in res:
        res[gg]["held"] = res[gg]["cases"] > 0 and res[gg]["ok"] == res[gg]["cases"]
    out = {"checks": res, "by_kind": by_kind, "fails": fails, "per_nu": per_nu, "seconds": round(time.time() - t0, 1)}
    (OUT / "typeD17.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({"checks": res, "by_kind": by_kind, "seconds": out["seconds"]}, indent=1))
    print("first failures:", json.dumps(fails[:6]))


if __name__ == "__main__":
    main()
