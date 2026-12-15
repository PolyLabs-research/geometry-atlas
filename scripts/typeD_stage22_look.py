"""Type D, stage 22, the look (docs/symmetry/typeD-22-predictions.md), capped at n <= 10 (Lemma 1) and n <= 9 (Lemma 2):
hooks nu = (m, 1^r). (1) the Goursat formula for the t = 1 orbits (vector x^(m-1-s) e_1 + e_2) against
the exotic rows; (2) the characterisation of N_2 for hook bitableaux."""
import sys, itertools
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from typeD_stage14 import load_tables, partitions
from ladder3_data import cocharge_kf, charge
from typeD_stage19_look import bitableaux, heads, xi_jd, n_of
from typeD_stage19 import N_of
tables, _ = load_tables()

def qbin(n, k):
    if k < 0 or k > n: return {}
    c = Counter()
    for S in itertools.combinations(range(n), k):
        c[sum(1 for j in S for i in range(j + 1, n) if i not in S)] += 1
    return dict(c)
@lru_cache(maxsize=None)
def Ht(mu):
    mu = tuple(x for x in mu if x)
    n = sum(mu)
    if n == 0: return {(): {0: 1}}
    out = {}
    for lam in partitions(n):
        c = cocharge_kf(lam, tuple(sorted(mu, reverse=True)))
        d = {e: v for e, v in enumerate(c) if v}
        if d: out[lam] = d
    return out
def pmul(a, b):
    r = Counter()
    for i, x in a.items():
        for j, y in b.items(): r[i + j] += x * y
    return r
def term(acc, coef, th, ps):
    """acc[(alpha, beta, degree t)] += coef(s) * Ht_th[X; s] * Ht_ps[tY; s], s = t^2"""
    for al, ca in Ht(th).items():
        for be, cb in Ht(ps).items():
            pr = pmul(pmul(coef, ca), cb)
            for e, v in pr.items():
                if v: acc[((al, be), sum(be) + 2 * e)] += v
def module_t1(m, r, s):
    acc = Counter()
    for u in range(1, r + 1):
        base = qbin(r - 1, u - 1)
        for k in range(s + 1, m):
            term(acc, base, (k,) + (1,) * u, (m - k,) + (1,) * (r - u))
            co = pmul(base, Counter({u - 1: 1, 0: -1}) if u - 1 > 0 else Counter())
            if co: term(acc, co, (k + 1,) + (1,) * (u - 1), (m - k,) + (1,) * (r - u))
        term(acc, pmul(base, {u - 1: 1}), (s + 1,) + (1,) * (u - 1), (m - s,) + (1,) * (r - u))
        term(acc, base, (m,) + (1,) * u, (1,) * (r - u))
    return {k: v for k, v in acc.items() if v}
ok = tot = 0
for n in range(3, 11):
    for m in range(2, n + 1):
        r = n - m
        if r < 1: continue
        nu = (m,) + (1,) * r
        for s in range(0, m):
            xi = ((s + 1,) + (1,) * r, (m - s - 1,) if m - s - 1 else ())
            # orbit (lambda; mu) with lambda = (s+1, 1^r), mu = nu - lambda = (m - s - 1)
            row = tables[n].row(xi)
            tot += 1; ok += module_t1(m, r, s) == row
print("Goursat formula for t = 1 hook orbits vs exotic rows:", ok, "of", tot)
# (2) N_2 characterisation
good = bad = 0
for n in range(3, 10):
    for m in range(2, n):
        r = n - m
        nu = (m,) + (1,) * r
        for al, be, w1, w2, a in bitableaux(nu):
            w = w1 + w2
            N1 = a[0]; N2 = N_of(list(w), len(w1), 1)
            pos2 = w.index(2)
            ones = [i for i, x in enumerate(w) if x == 1]
            if N1 == 0: pred = 0
            elif N1 == m: pred = 1
            else:
                L = max(i for i in ones if i < len(w1)); A = max(ones)
                pred = int(pos2 < L or pos2 > A)
            good += pred == N2; bad += pred != N2
print("N_2 characterisation:", good, "of", good + bad)
import json
(Path(__file__).resolve().parent.parent / "data/symmetry/typeD22_look.json").write_text(json.dumps({"lemma1_orbits_n_le_10": [ok, tot], "lemma2_copies_n_le_9": [good, good + bad]}, indent=1))
