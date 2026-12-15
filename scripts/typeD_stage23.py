"""Type D, stage 23 (docs/symmetry/typeD-23-predictions.md, registered at c08edcc): two long columns, the first block, and the
top orbit of every shape.

  S1  Lemma 1: (a) cyclage charge(u x) = charge(x u) + 1 (x != 1), every word of partition content of length 8;
      (b) charge(1^m u) = charge(u-hat) + |u|, every u with |u| = 7 and nu-hat_1 <= m <= nu-hat_1 + 2.
  S2  Lemma 2 (a) = (b) as operators on s_gamma, |gamma| <= 7, m <= 4; Corollary 7 J_m H~_theta = H~_(m,theta), |theta| = 8, 9.
  S3  Lemma 3, 11 <= |lambda| <= 14, every 0 <= M <= lambda_1.
  S4  Lemma 4: the rule with S = Y_gamma, |gamma| = 10, 11, m <= 6; independence of S, every S of shape gamma, |gamma| = 7,
      entries <= 4, m <= 4.
  S5  Proposition 5, every tableau P whose letters >= 1 have content c of size 7 (at most 5 positive parts, each <= 3), 0 <= m <= 4.
  S6  Theorem 6's middle step (genuine pairs = all pairs, straightened), every nu-hat |- 6, 7, every m, every T''.
  S7  Theorem 6, identity (E): rule-side top copies against J^X_m H~_nuhat[X + tY], every nu |- 13 with two long columns.
  S8  Lemma 8 over F_2, F_3 (|U| = 5, m <= 7) and F_5 (|U| <= 3, m <= 5).
  S9  Lemmas 9 and 10, module side, against the complete n = 11 exotic table.
  S10 Lemmas 9 and 10, rule side, all bitableaux with n = 9 and 10.
  S11 Theorem 11's closed formula against the exotic rows: every xi^(1,d) with d = 0 or d >= nu_2 - 1, every nu with n <= 11.
  reads  stage 17's remainder, split by what is now proved.
  split3  (added after the report) the open failures at three or more long columns, first block 1 <= d <= nu_2 - 2 vs
          later blocks and joins.
Writes data/symmetry/typeD23.json (one section per check).
Run: .venv/bin/python scripts/typeD_stage23.py MODE [MODE ...]   (modes: s1 ... s11, reads, light = s1 s2 s3 s4 s6 s8 s9 s11)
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
from ladder3_data import charge, cocharge_kf, reading_word, ssyt  # noqa: E402
from typeD_stage14 import Table, load_tables, partitions  # noqa: E402
from typeD_stage19_look import bitableaux, tabs  # noqa: E402
from typeD_stage20_lemmas import pieri_h  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
RES = OUT / "typeD23.json"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.0f} s]", *a, flush=True)


def save(section, payload):
    import fcntl
    with open(str(RES) + ".lock", "w") as lk:          # two units may run at once
        fcntl.flock(lk, fcntl.LOCK_EX)
        out = json.loads(RES.read_text()) if RES.exists() else {}
        out[section] = payload
        RES.write_text(json.dumps(out, indent=1))
        fcntl.flock(lk, fcntl.LOCK_UN)
    log(section, json.dumps(payload)[:400])


# ---------------------------------------------------------------- shapes and symmetric functions

def conj(lam):
    return tuple(sum(1 for x in lam if x > j) for j in range(lam[0])) if lam else ()


def straighten(alpha):
    """s_alpha for an integer sequence: None (zero) or (sign, partition)."""
    l = len(alpha)
    v = [alpha[i] + (l - 1 - i) for i in range(l)]
    if len(set(v)) < l or min(v) < 0:
        return None
    order = sorted(range(l), key=lambda i: -v[i])
    sign, seen = 1, [False] * l
    for i in range(l):
        if not seen[i]:
            j, cyc = i, 0
            while not seen[j]:
                seen[j] = True
                j = order[j]
                cyc += 1
            if cyc % 2 == 0:
                sign = -sign
    w = sorted(v, reverse=True)
    lam = tuple(w[i] - (l - 1 - i) for i in range(l))
    return sign, tuple(x for x in lam if x)


def hs_below(lam):
    """(mu, set of strip columns) for every mu with lam/mu a horizontal strip."""
    lc = conj(lam)
    for drop in itertools.product((0, 1), repeat=len(lc)):
        mc = [lc[j] - drop[j] for j in range(len(lc))]
        if any(mc[j] < mc[j + 1] for j in range(len(mc) - 1)):
            continue
        mu = conj(tuple(x for x in mc if x)) if any(mc) else ()
        yield mu, frozenset(j + 1 for j in range(len(lc)) if drop[j])


def hs_remove(lam, size):
    return [mu for mu, cols in hs_below(lam) if len(cols) == size]


def vs_remove(lam, size):
    return [conj(mu) if mu else () for mu in hs_remove(conj(lam), size)] if lam else ([()] if size == 0 else [])


def cnt(c):
    return Counter({k: v for k, v in c.items() if v})


def sfclean(F):
    return {k: cnt(v) for k, v in F.items() if cnt(v)}


@lru_cache(maxsize=None)
def Ht(mu):
    """modified Hall-Littlewood {lam: Counter(q-exp: coeff)}"""
    mu = tuple(x for x in mu if x)
    if not mu:
        return {(): Counter({0: 1})}
    out = {}
    for lam in partitions(sum(mu)):
        c = Counter({e: v for e, v in enumerate(cocharge_kf(lam, mu)) if v})
        if c:
            out[lam] = c
    return out


@lru_cache(maxsize=None)
def jing_schur(m, gam):
    """Lemma 2(a): J_m s_gamma = sum over gamma/gt horizontal strips of q^|gt| s_(m + |gamma/gt|, gt)."""
    out = defaultdict(Counter)
    for gt, cols in hs_below(gam) if gam else [((), frozenset())]:
        s = straighten((m + len(cols),) + tuple(gt))
        if s:
            out[s[1]][sum(gt)] += s[0]
    return sfclean(out)


def jing_schur_b(m, gam):
    """Lemma 2(b): sum_i q^{|gamma| - i} h_{m+i} h_i[(1-q)X]^perp s_gamma, with h_i[(1-q)X] = sum_{a+j=i} (-q)^j h_a e_j."""
    out = defaultdict(Counter)
    n = sum(gam)
    for i in range(0, n + 1):
        for a in range(0, i + 1):
            j = i - a
            for zeta in hs_remove(gam, a) if gam else ([()] if a == 0 else []):
                for eta in vs_remove(zeta, j):
                    for lam in pieri_h(m + i, eta):
                        out[lam][n - i + j] += (-1) ** j
    return sfclean(out)


def apply_jing_X(m, F):
    """J^X_m on a bi-symmetric function {((alpha, beta), d): c}, d the t-degree (q = t^2)."""
    out = Counter()
    for ((al, be), d), c in F.items():
        for lam, poly in jing_schur(m, al).items():
            for e, v in poly.items():
                out[((lam, be), d + 2 * e)] += c * v
    return cnt(out)


def times_h_X(k, F):
    out = Counter()
    for ((al, be), d), c in F.items():
        for a2 in pieri_h(k, al):
            out[((a2, be), d)] += c
    return cnt(out)


def swap(F, shift):
    return cnt({((be, al), d + shift): c for ((al, be), d), c in F.items()})


def fdiff(A, B):
    c = Counter(A)
    c.subtract(B)
    return cnt(c)


# ---------------------------------------------------------------- insertion

def insert(P, x):
    P = [list(r) for r in P]
    for r in P:
        for j, y in enumerate(r):
            if y > x:
                r[j], x = x, y
                break
        else:
            r.append(x)
            return P
    P.append([x])
    return P


def ptab(word):
    P = []
    for x in word:
        P = insert(P, x)
    return tuple(tuple(r) for r in P)


def reverse_bump(P, r):
    P = [list(x) for x in P]
    x = P[r].pop()
    if not P[r]:
        P.pop(r)
    for rr in range(r - 1, -1, -1):
        row = P[rr]
        j = max(k for k in range(len(row)) if row[k] < x)
        row[j], x = x, row[j]
    return P, x


def pieri_pairs(S):
    """(mu, cols, L, R) for every horizontal strip gamma/mu of S: L.R = S."""
    gam = tuple(len(r) for r in S)
    gc = conj(gam)
    for drop in itertools.product((0, 1), repeat=len(gc)):
        mc = [gc[j] - drop[j] for j in range(len(gc))]
        if any(mc[j] < mc[j + 1] for j in range(len(mc) - 1)):
            continue
        Q = [list(r) for r in S]
        R = []
        for j in reversed(range(len(gc))):
            if drop[j]:
                Q, x = reverse_bump(Q, gc[j] - 1)
                R.append(x)
        yield tuple(len(r) for r in Q), frozenset(j + 1 for j in range(len(gc)) if drop[j]), Q, R[::-1]


def word_of(T):
    return [a for row in reversed(T) for a in row] if T else []


def tables_to_11():
    tables, same = load_tables()
    assert all(same.values()), same
    tables[11] = Table(json.loads((OUT / "exotic_rows_all11.json").read_text())["B11"])
    return tables


@lru_cache(maxsize=None)
def bottom_small(nu):
    """H~_nu[X + tY] from all bitableaux (the bottom identity), for |nu| < 3."""
    nn = sum(i * x for i, x in enumerate(nu))
    out = Counter()
    for al, be, w1, w2, a in bitableaux(nu):
        out[((al, be), sum(be) + 2 * (nn - charge(w1 + w2)))] += 1
    return dict(out)


def bottom_row(nu, tables):
    nu = tuple(x for x in nu if x)
    if not nu:
        return {(((), ()), 0): 1}
    if sum(nu) < 3:
        return bottom_small(nu)
    return tables[sum(nu)].row(((), nu))


def first_block_row(nu, d, tab):
    lam = tuple(x for x in (max(p - d, 0) for p in nu) if x)
    mu = tuple(x for x in (min(p, d) for p in nu) if x)
    return tab.row((lam, mu))


# ---------------------------------------------------------------- S1

def s1():
    cyc = Counter()
    for mu in partitions(8):
        letters = [i + 1 for i, x in enumerate(mu) for _ in range(x)]
        for w in set(itertools.permutations(letters)):
            w = list(w)
            if w[0] != 1:
                cyc[charge(w[1:] + w[:1]) == charge(w) + 1] += 1
    pre = Counter()
    for nh in partitions(7):
        letters = [i + 1 for i, x in enumerate(nh) for _ in range(x)]
        for w in set(itertools.permutations(letters)):
            u = [x + 1 for x in w]
            cw = charge(list(w))
            for m in range(nh[0], nh[0] + 3):
                pre[charge([1] * m + u) == cw + 7] += 1
    save("S1", {"cyclage_words": cyc[True] + cyc[False], "cyclage_held": cyc[True],
                "prefix_cases": pre[True] + pre[False], "prefix_held": pre[True]})


# ---------------------------------------------------------------- S2

def s2():
    ab = Counter()
    for n in range(0, 8):
        for gam in (partitions(n) if n else [()]):
            for m in range(0, 5):
                ab[jing_schur(m, gam) == jing_schur_b(m, gam)] += 1
    log("S2 (a)=(b)", dict(ab))
    c7 = Counter()
    for n in (8, 9):
        for th in partitions(n):
            for m in range(th[0], th[0] + 3):
                acc = defaultdict(Counter)
                for gam, poly in Ht(th).items():
                    for lam, c in jing_schur(m, gam).items():
                        for e1, v1 in poly.items():
                            for e2, v2 in c.items():
                                acc[lam][e1 + e2] += v1 * v2
                c7[sfclean(acc) == Ht((m,) + th)] += 1
            log("S2 Cor 7, theta", th, dict(c7))
    save("S2", {"ab_cases": ab[True] + ab[False], "ab_held": ab[True], "cor7_cases": c7[True] + c7[False], "cor7_held": c7[True]})


# ---------------------------------------------------------------- S3

def s3():
    res = Counter()
    for n in range(11, 15):
        for lam in partitions(n):
            terms = [(mu, cols, straighten((n - sum(mu),) + tuple(mu))) for mu, cols in hs_below(lam)]
            for M in range(0, lam[0] + 1):
                need = frozenset(range(1, M + 1))
                tot = Counter()
                for mu, cols, s in terms:
                    if s and need <= cols:
                        tot[s[1]] += s[0]
                res[cnt(tot) == Counter({lam: 1})] += 1
        log("S3 n", n, dict(res))
    save("S3", {"cases": res[True] + res[False], "held": res[True]})


# ---------------------------------------------------------------- S4

def rule_lambda(gam, mu, cols, m):
    """Lemma 4's rule: the shape of L . 0^m . R."""
    d = sum(1 for c in cols if c <= m)
    Cp = set(c for c in cols if c > m)
    c = m + 1
    while d:
        if c not in Cp:
            Cp.add(c)
            d -= 1
        c += 1
    mc = list(conj(mu)) if mu else []
    width = max([m, len(mc)] + list(Cp))
    mc += [0] * (width - len(mc))
    lc = [mc[j] + 1 if j + 1 <= m else mc[j] + (1 if j + 1 in Cp else 0) for j in range(width)]
    lc = [x for x in lc if x]
    return conj(tuple(lc)) if lc else ()


def s4():
    yam = Counter()
    for n in (10, 11):
        for gam in partitions(n):
            S = [[i + 1] * g for i, g in enumerate(gam)]
            for mu, cols, L, R in pieri_pairs(S):
                wL = word_of(L)
                for m in range(0, 7):
                    lam = tuple(len(r) for r in ptab(wL + [0] * m + R))
                    yam[lam == rule_lambda(gam, mu, cols, m)] += 1
        log("S4 Y_gamma n", n, dict(yam))
    seen = {}
    ind = Counter()
    for gam in partitions(7):
        if len(gam) > 4:
            continue
        for content in itertools.product(range(8), repeat=4):
            if sum(content) != 7:
                continue
            for S in ssyt(gam, content):
                for mu, cols, L, R in pieri_pairs(S):
                    wL = word_of(L)
                    for m in range(0, 5):
                        lam = tuple(len(r) for r in ptab(wL + [0] * m + R))
                        key = (gam, mu, m)
                        ok = lam == rule_lambda(gam, mu, cols, m) and seen.setdefault(key, lam) == lam
                        ind[ok] += 1
    save("S4", {"yamanouchi_cases": yam[True] + yam[False], "yamanouchi_held": yam[True],
                "independence_cases": ind[True] + ind[False], "independence_held": ind[True], "keys": len(seen)})


# ---------------------------------------------------------------- S5

def tabs_of_content(c):
    n = sum(c)
    if n == 0:
        return [((), [])]
    out = []
    for lam in partitions(n):
        for T in ssyt(lam, tuple(c)):
            out.append((lam, T))
    return out


def s5():
    contents = []
    for L in range(1, 6):
        for c in itertools.product(range(1, 4), repeat=L):
            if sum(c) == 7:
                contents.append(list(c))
    res = Counter()
    nclass = 0
    for c in contents:
        L = len(c)
        pairs = []
        for cR in itertools.product(*[range(x + 1) for x in c]):
            R = [i + 1 for i in range(L) for _ in range(cR[i])]
            cL = [c[i] - cR[i] for i in range(L)]
            for gam, TL in tabs_of_content(cL):
                pairs.append((R, gam, TL, word_of(TL)))
        for m in range(0, 5):
            classes = defaultdict(Counter)
            valid = Counter()
            for R, gam, TL, wL in pairs:
                P = ptab(wL + [0] * m + R)
                a = len(R)
                ell = gam[0] if gam else 0
                if ell <= m + a and all(TL[0][m + i] > R[i] for i in range(max(0, ell - m))):
                    valid[P] += 1
                s = straighten((m + a,) + tuple(gam))
                if s:
                    classes[P][s[1]] += s[0]
            for P in set(classes) | set(valid):
                nclass += 1
                res[cnt(classes[P]) == Counter({tuple(len(r) for r in P): 1}) and valid[P] == 1] += 1
        log("S5 content", c, dict(res))
    save("S5", {"contents": len(contents), "classes": nclass, "held": res[True]})


# ---------------------------------------------------------------- S6

def s6():
    res = Counter()
    for size in (6, 7):
        for nuhat in partitions(size):
            nn = sum(i * x for i, x in enumerate(nuhat))
            L = len(nuhat)
            for c2 in itertools.product(*[range(x + 1) for x in nuhat]):
                T2s = [(beta, word_of(T)) for beta, T in tabs_of_content(list(c2))]
                rest = [nuhat[i] - c2[i] for i in range(L)]
                pairs = []
                for cR in itertools.product(*[range(x + 1) for x in rest]):
                    R = [i + 1 for i in range(L) for _ in range(cR[i])]
                    cL = [rest[i] - cR[i] for i in range(L)]
                    for gam, TL in tabs_of_content(cL):
                        pairs.append((R, gam, TL, word_of(TL)))
                for m in range(nuhat[0], size + 1):
                    for beta, w2 in T2s:
                        F, G = Counter(), Counter()
                        for R, gam, TL, wL in pairs:
                            st = nn - charge(R + w2 + wL) + len(wL)
                            a = len(R)
                            ell = gam[0] if gam else 0
                            s = straighten((m + a,) + tuple(gam))
                            if s:
                                F[(s[1], st)] += s[0]
                            if ell <= m + a and all(TL[0][m + i] > R[i] for i in range(max(0, ell - m))):
                                G[((m + a,) + tuple(gam), st)] += 1
                        res[cnt(F) == cnt(G)] += 1
            log("S6 nuhat", nuhat, dict(res))
    save("S6", {"cases": res[True] + res[False], "held": res[True]})


# ---------------------------------------------------------------- S7

def top_copies(nu):
    """rule side of the top orbit: bitableaux with all nu_1 ones in T'."""
    m, nuhat = nu[0], nu[1:]
    nn = sum(i * x for i, x in enumerate(nu))
    out = Counter()
    count = 0
    for a in itertools.product(*[range(x + 1) for x in nuhat]):
        b = tuple(x - y for x, y in zip(nuhat, a))
        ca, cb = (m,) + a, (0,) + b
        Ta = [(al, word_of(T)) for al in partitions(m + sum(a)) if al[0] >= m for T in tabs(al, ca)]
        Tb = [(be, word_of(T)) for be in (partitions(sum(b)) if sum(b) else [()]) for T in tabs(be, cb)]
        for al, w1 in Ta:
            for be, w2 in Tb:
                out[((al, be), sum(be) + 2 * (nn - charge(w1 + w2)))] += 1
                count += 1
    return cnt(out), count


def s7(tables):
    res = Counter()
    copies = 0
    for m in range(2, 12):
        for b in range(1, (13 - m) // 2 + 1):
            c = 13 - m - 2 * b
            nu = (m,) + (2,) * b + (1,) * c
            rule, k = top_copies(nu)
            copies += k
            module = apply_jing_X(m, bottom_row(nu[1:], tables))
            res[rule == module] += 1
            log("S7", nu, "copies", k, "held" if rule == module else "FAILED")
    save("S7", {"shapes": res[True] + res[False], "held": res[True], "copies": copies})


# ---------------------------------------------------------------- S8

def rank_mod(M, p):
    M = [r[:] for r in M]
    r = 0
    if not M:
        return 0
    for c in range(len(M[0])):
        piv = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r


def lemma8_case(p, m, k, U):
    offs = [m]
    for u in U:
        offs.append(offs[-1] + u)
    dim = offs[-1]

    def xmap(v):
        w = [0] * dim
        for i in range(m - 1):
            w[i + 1] = v[i]
        for bl, u in enumerate(U):
            o = offs[bl]
            for i in range(u - 1):
                w[o + i + 1] = v[o + i]
        return w

    counts = Counter()
    for psi in itertools.product(*[list(itertools.product(range(p), repeat=u)) for u in U]):
        basis = []
        for i in range(m - k, m):
            v = [0] * dim
            v[i] = 1
            basis.append(v)
        for bl, u in enumerate(U):
            low = m - k - u
            for j in range(u):
                v = [0] * dim
                v[offs[bl] + j] = 1
                for t, cf in enumerate(psi[bl]):
                    deg = low + t + j
                    if deg < m - k:
                        v[deg] = (v[deg] + cf) % p
                basis.append(v)
        ranks = [len(basis)]
        cur = basis
        while ranks[-1]:
            cur = [xmap(v) for v in cur]
            ranks.append(rank_mod(cur, p))
        lc = [ranks[j] - ranks[j + 1] for j in range(len(ranks) - 1)]
        counts[conj(tuple(x for x in lc if x)) if lc and lc[0] else ()] += 1
    nhom = p ** sum(U)
    left = Counter()
    for lam, c in counts.items():
        for nu, poly in Ht(lam).items():
            left[nu] += c * sum(v * p ** e for e, v in poly.items())
    right = Counter()
    for nu, poly in Ht(U).items():
        val = sum(v * p ** e for e, v in poly.items())
        for nu2 in pieri_h(k, nu):
            right[nu2] += nhom * val
    return cnt(left) == cnt(right)


def s8():
    res = Counter()
    for p, sizes, mmax in ((2, (5,), 7), (3, (5,), 7), (5, (1, 2, 3), 5)):
        for size in sizes:
            for U in partitions(size):
                for m in range(2, mmax + 1):
                    for k in range(1, m):
                        if U[0] > m - k:
                            continue
                        res[lemma8_case(p, m, k, U)] += 1
        log("S8 p", p, dict(res))
    save("S8", {"cases": res[True] + res[False], "held": res[True]})


# ---------------------------------------------------------------- S9

def module_stratum(nu, k, tables):
    tab = tables[sum(nu)]
    m = nu[0]
    A = first_block_row(nu, m - k, tab)
    B = first_block_row(nu, m - k - 1, tab) if k < m else {}
    return fdiff(A, B)


def s9(tables):
    l9, l10 = Counter(), Counter()
    for nu in partitions(11):
        m = nu[0]
        nu2 = nu[1] if len(nu) > 1 else 0
        for k in range(1, m - nu2 + 1):
            nuk = tuple(sorted((m - k,) + nu[1:], reverse=True))
            lhs = module_stratum(nu, k, tables)
            if sum(nuk) >= 3:
                rhs = times_h_X(k, module_stratum(nuk, 0, tables))
            else:
                rhs = times_h_X(k, swap(apply_jing_X(nuk[0], bottom_row(nuk[1:], tables)), sum(nuk)) if nuk else {(((), ()), 0): 1})
            l9[lhs == rhs] += 1
        l10[module_stratum(nu, 0, tables) == swap(module_stratum(nu, m, tables), 11)] += 1
    save("S9", {"lemma9_cases": l9[True] + l9[False], "lemma9_held": l9[True],
                "lemma10_cases": l10[True] + l10[False], "lemma10_held": l10[True]})


# ---------------------------------------------------------------- S10

RULE_STRATA = {}


def rule_strata(nu):
    nu = tuple(x for x in nu if x)
    if nu not in RULE_STRATA:
        nn = sum(i * x for i, x in enumerate(nu))
        st = defaultdict(Counter)
        if not nu:
            st[0][(((), ()), 0)] = 1
        else:
            for al, be, w1, w2, a in bitableaux(nu):
                st[a[0]][((al, be), sum(be) + 2 * (nn - charge(w1 + w2)))] += 1
        RULE_STRATA[nu] = {k: cnt(v) for k, v in st.items()}
    return RULE_STRATA[nu]


def s10():
    l9, l10 = Counter(), Counter()
    for n in range(1, 11):
        for nu in partitions(n):
            st = rule_strata(nu)
            if n < 9:
                continue
            m = nu[0]
            nu2 = nu[1] if len(nu) > 1 else 0
            for k in range(1, m - nu2 + 1):
                nuk = tuple(sorted((m - k,) + nu[1:], reverse=True))
                l9[st.get(k, Counter()) == times_h_X(k, rule_strata(nuk).get(0, Counter()))] += 1
            l10[st.get(0, Counter()) == swap(st.get(m, Counter()), n)] += 1
        log("S10 n", n, "L9", dict(l9), "L10", dict(l10))
    save("S10", {"lemma9_cases": l9[True] + l9[False], "lemma9_held": l9[True],
                 "lemma10_cases": l10[True] + l10[False], "lemma10_held": l10[True]})


# ---------------------------------------------------------------- S11

def top_formula(m, nuhat, tables):
    return apply_jing_X(m, bottom_row(nuhat, tables))


def s11(tables):
    res = Counter()
    for n in range(3, 12):
        for nu in partitions(n):
            m, nuhat = nu[0], nu[1:]
            nu2 = nuhat[0] if nuhat else 0
            bottom = bottom_row(nu, tables)
            strata = {0: swap(top_formula(m, nuhat, tables), n)}
            for k in range(1, m - nu2 + 1):
                strata[k] = times_h_X(k, swap(top_formula(m - k, nuhat, tables), n - k))
            for d in range(0, m + 1):
                if d == 0:
                    formula = Counter(top_formula(m, nuhat, tables))          # Theorem 6
                elif d >= nu2 - 1:
                    formula = Counter(bottom)                                 # bottom minus the low strata
                    for k in range(0, m - d):
                        formula.subtract(strata[k])
                else:
                    continue
                res[cnt(formula) == cnt(first_block_row(nu, d, tables[n]))] += 1
        log("S11 n", n, dict(res))
    save("S11", {"orbits": res[True] + res[False], "held": res[True]})


# ---------------------------------------------------------------- reads

def reads():
    import typeD_stage17 as s17
    from typeD_stage3 import candidates
    tables, _ = load_tables()
    COL = s17.column_chars(tables)
    hcache = {}

    def H(c, which, r):
        key = (c, which, r)
        if key not in hcache:
            hcache[key] = s17.h(r, COL[c][which])
        return hcache[key]

    split = Counter()
    for n in range(3, 11):
        for nu in partitions(n):
            X = [(tuple(l), tuple(mm)) for l, mm in candidates(nu)]
            if len(X) < 2:
                continue
            kd = s17.kind(nu)
            if kd == "proved":
                continue
            m = nu[0]
            nu2 = nu[1] if len(nu) > 1 else 0
            fb = {}
            for d in range(0, m + 1):
                fb[(tuple(x for x in (max(p - d, 0) for p in nu) if x), tuple(x for x in (min(p, d) for p in nu) if x))] = d
            bottom = tables[n].row(((), nu))
            cols = Counter(s17.conj(nu))
            for x in X:
                rB = Counter(s17.conj(x[1]))
                U = s17.ONE
                for c, m_c in cols.items():
                    phi = {}
                    for i in range(rB.get(c, 0) + 1):
                        phi = s17.add(phi, s17.mul(H(c, 0, i), H(c, 1, m_c - i)))
                    U = s17.mul(U, phi)
                R = s17.to_schur(U)
                row = tables[n].row(x)
                fails = sum(1 for key, mult in bottom.items() if row.get(key, 0) != min(mult, R.get(key, 0)))
                if not fails:
                    continue
                if kd == "hook":
                    cat = "hooks (stages 20, 22)"
                elif x in fb and nu2 == 2:
                    cat = "first block, two long columns (stage 23)"
                elif x in fb and (fb[x] == 0 or fb[x] >= nu2 - 1):
                    cat = "first block, d = 0 or d >= nu_2 - 1, nu_2 >= 3 (stage 23)"
                elif nu2 == 2:
                    cat = "left: two long columns, later blocks and joins"
                else:
                    cat = "left: three or more long columns"
                split[cat] += fails
        log("reads n", n, dict(split))
    split["total"] = sum(v for k, v in split.items())
    save("reads", dict(split))


# ---------------------------------------------------------------- split3 (added after the report, 2026-12-15)

def split3():
    """Split stage 17's open failures at shapes with three or more long columns (nu_2 >= 3): the first-block orbits not covered
    by Theorem 11 (1 <= d <= nu_2 - 2) against the later blocks and joins. Added after the report, on review of the site update."""
    import typeD_stage17 as s17
    from typeD_stage3 import candidates
    tables, _ = load_tables()
    COL = s17.column_chars(tables)
    hcache = {}

    def H(c, which, r):
        key = (c, which, r)
        if key not in hcache:
            hcache[key] = s17.h(r, COL[c][which])
        return hcache[key]

    split, orbits = Counter(), Counter()
    for n in range(3, 11):
        for nu in partitions(n):
            if len(nu) < 3 or nu[1] < 3 or s17.kind(nu) == "proved":
                continue
            m, nu2 = nu[0], nu[1]
            fb = {}
            for d in range(m + 1):
                fb[(tuple(x for x in (max(p - d, 0) for p in nu) if x), tuple(x for x in (min(p, d) for p in nu) if x))] = d
            bottom = tables[n].row(((), nu))
            cols = Counter(s17.conj(nu))
            for x in [(tuple(l), tuple(mm)) for l, mm in candidates(nu)]:
                if x in fb and (fb[x] == 0 or fb[x] >= nu2 - 1):
                    continue
                cat = "first block, 1 <= d <= nu_2 - 2" if x in fb else "later blocks and joins"
                rB = Counter(s17.conj(x[1]))
                U = s17.ONE
                for c, m_c in cols.items():
                    phi = {}
                    for i in range(rB.get(c, 0) + 1):
                        phi = s17.add(phi, s17.mul(H(c, 0, i), H(c, 1, m_c - i)))
                    U = s17.mul(U, phi)
                R = s17.to_schur(U)
                row = tables[n].row(x)
                split[cat] += sum(1 for key, mult in bottom.items() if row.get(key, 0) != min(mult, R.get(key, 0)))
                orbits[cat] += 1
    save("reads_split3", {"failures": dict(split), "orbits": dict(orbits), "total": sum(split.values())})


def main() -> None:
    modes = sys.argv[1:] or ["light"]
    if "light" in modes:
        modes = ["s1", "s2", "s3", "s4", "s6", "s8", "s9", "s11"] + [x for x in modes if x != "light"]
    tables = tables_to_11() if any(x in modes for x in ("s7", "s9", "s11")) else None
    for mode in modes:
        log("start", mode)
        if mode in ("s7", "s9", "s11"):
            globals()[mode](tables)
        else:
            globals()[mode]()
    log("done", modes)


if __name__ == "__main__":
    main()
