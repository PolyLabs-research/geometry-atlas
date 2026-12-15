"""Type D, stage 22 (docs/symmetry/typeD-22-predictions.md, registered at a08ed19): the remainder for hooks, every orbit.

  H1  Lemma 1 (Goursat formula M_s for the orbits (1, s) of nu = (m, 1^r)) against the complete n = 11 exotic table.
  H2  Lemma 2 (N_2 = 1 iff the 2 lies in row 2 of T' or row 1 of T'', when 1 <= N_1 <= m-1) on every hook bitableau, n = 10, 11.
  H3  Lemma 4: F(j, b) = h_j Ht_(1^b), F1 = Ht_(j+1, 1^(b-1)), F2 = F - F1, by enumeration, j + b <= 10.
  H4  Theorem 5's steps, every hook with n <= 11 and 1 <= k <= m-1: Psi_k (copies with N_1 = k, N_2 = 1, from the rule) equals
      A_k + B_k (Lemma 4) and equals M_(k-1) - M_k (Lemma 1).
  H5  Proposition 6: charge(w(T')w(T'')) - charge(w(T'')w(T')) = r N_2 - a (1 <= N_1 <= m-1), r - a (N_1 = m), -a (N_1 = 0),
      every hook bitableau with n <= 11 (a = single letters in T').
Writes data/symmetry/typeD22.json.
Run: .venv/bin/python scripts/typeD_stage22.py
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder3_data import charge, cocharge_kf, reading_word, ssyt  # noqa: E402
from typeD_stage14 import Table, partitions  # noqa: E402
from typeD_stage19 import N_of  # noqa: E402
from typeD_stage19_look import bitableaux  # noqa: E402
from typeD_stage20_lemmas import pieri_h  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def qbin(n, k):
    if k < 0 or k > n or n < 0:
        return Counter()
    c = Counter()
    for S in itertools.combinations(range(n), k):
        c[sum(1 for j in S for i in range(j + 1, n) if i not in S)] += 1
    return c


def pmul(a, b):
    r = Counter()
    for i, x in a.items():
        for j, y in b.items():
            r[i + j] += x * y
    return r


def padd(a, b, sc=1):
    r = Counter(a)
    for k, v in b.items():
        r[k] += sc * v
    return Counter({k: v for k, v in r.items() if v})


@lru_cache(maxsize=None)
def Ht(mu):
    """modified Hall-Littlewood as {lam: Counter(q-degree: coeff)}"""
    mu = tuple(sorted((x for x in mu if x), reverse=True))
    if not mu:
        return {(): Counter({0: 1})}
    out = {}
    for lam in partitions(sum(mu)):
        c = Counter({e: v for e, v in enumerate(cocharge_kf(lam, mu)) if v})
        if c:
            out[lam] = c
    return out


def sf_add(A, B, sc=1):
    R = {k: Counter(v) for k, v in A.items()}
    for lam, c in B.items():
        R[lam] = padd(R.get(lam, Counter()), c, sc)
    return {k: v for k, v in R.items() if v}


@lru_cache(maxsize=None)
def F_all(j, b):
    """h_j Ht_(1^b)"""
    R = {}
    for lam, c in Ht((1,) * b).items():
        for nu in pieri_h(j, lam):
            R[nu] = padd(R.get(nu, Counter()), c)
    return {k: v for k, v in R.items() if v}


def F1(j, b):
    return Ht((j + 1,) + (1,) * (b - 1)) if b >= 1 else {}


def F2(j, b):
    return sf_add(F_all(j, b), F1(j, b), -1)


def term(acc, coef, fX, gY):
    for al, ca in fX.items():
        for be, cb in gY.items():
            pr = pmul(pmul(coef, ca), cb)
            for e, v in pr.items():
                if v:
                    acc[((al, be), sum(be) + 2 * e)] += v


def clean(c):
    return {k: v for k, v in c.items() if v}


def module_t1(m, r, s):
    acc = Counter()
    for u in range(1, r + 1):
        base = qbin(r - 1, u - 1)
        for k in range(s + 1, m):
            term(acc, base, Ht((k,) + (1,) * u), Ht((m - k,) + (1,) * (r - u)))
            if u - 1 > 0:
                term(acc, pmul(base, Counter({u - 1: 1, 0: -1})), Ht((k + 1,) + (1,) * (u - 1)), Ht((m - k,) + (1,) * (r - u)))
        term(acc, pmul(base, Counter({u - 1: 1})), Ht((s + 1,) + (1,) * (u - 1)), Ht((m - s,) + (1,) * (r - u)))
        term(acc, base, Ht((m,) + (1,) * u), Ht((1,) * (r - u)))
    return clean(acc)


def AB(m, r, k):
    acc = Counter()
    for a in range(1, r + 1):
        term(acc, pmul(Counter({r: 1}), qbin(r - 1, a - 1)), F2(k, a), F_all(m - k, r - a))
    for a in range(0, r):
        term(acc, pmul(Counter({a: 1}), qbin(r - 1, a)), F_all(k, a), F1(m - k, r - a))
    return clean(acc)


def h3(maxtot=10):
    tal = Counter()
    for j in range(0, maxtot):
        for b in range(1, maxtot - j + 1):
            cont = (j,) + (1,) * b if j else (1,) * b
            got = {"all": {}, "row1": {}, "row2": {}}
            for gam in partitions(j + b):
                for T in ssyt(gam, cont):
                    w = reading_word(T)
                    first = 2 if j else 1                       # d_1
                    letters = list(range(first, first + b))
                    pos = [w.index(d) for d in letters]
                    cm = sum(b - (d + 1) for d in range(b - 1) if pos[d] > pos[d + 1])
                    row = next(i for i, R in enumerate(T) if first in R)
                    for key in ("all", "row1" if row == 0 else "row2"):
                        got[key].setdefault(gam, Counter())[cm] += 1
            want = {"all": F_all(j, b), "row1": F1(j, b) if j else F_all(j, b), "row2": F2(j, b) if j else {}}
            for key in got:
                g = {k: clean(v) for k, v in got[key].items() if clean(v)}
                w_ = {k: clean(v) for k, v in want[key].items() if clean(v)}
                tal[key] += g == w_
                tal["cases"] += 1 if key == "all" else 0
    return dict(tal)


def main() -> None:
    t0 = time.time()
    res = {}
    # H1
    all11 = json.loads((OUT / "exotic_rows_all11.json").read_text())
    t11 = Table(all11["B11"])
    ok = tot = 0
    for m in range(2, 11):
        r = 11 - m
        for s in range(0, m):
            xi = ((s + 1,) + (1,) * r, (m - s - 1,) if m - s - 1 else ())
            tot += 1
            ok += module_t1(m, r, s) == t11.row(xi)
    res["H1"] = {"orbits": tot, "held": ok}
    print("H1", res["H1"], f"[{time.time() - t0:.0f} s]", flush=True)
    # H3
    res["H3"] = h3(10)
    print("H3", res["H3"], f"[{time.time() - t0:.0f} s]", flush=True)
    # H2, H4, H5
    h2 = Counter(); h4 = Counter(); h5 = Counter()
    for n in range(3, 12):
        for m in range(2, n):
            r = n - m
            nu = (m,) + (1,) * r
            nn = sum(i * x for i, x in enumerate(nu))
            psi = {k: Counter() for k in range(1, m)}
            for al, be, w1, w2, a in bitableaux(nu):
                w = w1 + w2
                N1 = a[0]
                N2 = N_of(list(w), len(w1), 1)
                deg = sum(be) + 2 * (nn - charge(w))
                if n >= 10:
                    if N1 == 0:
                        pred = 0
                    elif N1 == m:
                        pred = 1
                    else:
                        p2 = w.index(2)
                        ones = [i for i, x in enumerate(w) if x == 1]
                        pred = int(p2 < max(i for i in ones if i < len(w1)) or p2 > max(ones))
                    h2[pred == N2] += 1
                asingle = sum(al) - N1
                diff = charge(w) - charge(w2 + w1)
                want = (r * N2 - asingle) if 1 <= N1 <= m - 1 else (r - asingle if N1 == m else -asingle)
                h5[diff == want] += 1
                if 1 <= N1 <= m - 1 and N2 == 1:
                    psi[N1][((al, be), deg)] += 1
            for k in range(1, m):
                P = clean(psi[k])
                h4["cases"] += 1
                h4["Psi_eq_AB"] += P == AB(m, r, k)
                Mk1, Mk = module_t1(m, r, k - 1), module_t1(m, r, k)
                D = clean(Counter({**{kk: Mk1.get(kk, 0) - Mk.get(kk, 0) for kk in set(Mk1) | set(Mk)}}))
                h4["Psi_eq_D"] += P == D
        print(f"n={n}: H2 {h2[True]}/{h2[True] + h2[False]}, H4 {dict(h4)}, H5 {h5[True]}/{h5[True] + h5[False]} "
              f"[{time.time() - t0:.0f} s]", flush=True)
    res["H2"] = {"copies": h2[True] + h2[False], "held": h2[True]}
    res["H4"] = dict(h4)
    res["H5"] = {"copies": h5[True] + h5[False], "held": h5[True]}
    res["seconds"] = round(time.time() - t0, 1)
    (OUT / "typeD22.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
