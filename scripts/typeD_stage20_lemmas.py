"""Type D, stage 20: checks of the two lemmas behind the hook theorem (the third note, Lemma 6.7 and Theorem 6.8). Both are proved in
the note; these runs were made after registration and are not registered predictions.

  shuffle  for every word x on 1..a and y on a+1..n (each letter once), n <= 8: the shuffles starting with a letter of x have
           sum q^comaj = [n-1, a-1]_q q^(comaj x + comaj y)  (Lemma 6.7, first identity), and those starting with y give
           q^a [n-1, a]_q q^(comaj x + comaj y)  (second identity).
  pieri    q^u h_k Ht_(1^u) = Ht_(k,1^u) + (q^u - 1) Ht_(k+1,1^(u-1)) for k, u >= 1, k + u <= 11, with Ht the modified
           Hall-Littlewood functions (cocharge Kostka-Foulkes polynomials) and h_k Ht by the Pieri rule.
Writes data/symmetry/typeD20_lemmas.json.
Run: .venv/bin/python scripts/typeD_stage20_lemmas.py
"""

from __future__ import annotations

import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder3_data import cocharge_kf  # noqa: E402
from typeD_stage14 import partitions  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "data/symmetry"


def comaj(w):
    n = len(w)
    return sum(n - d for d in range(1, n) if w[d - 1] > w[d])


def qbinom(n, k):
    if k < 0 or k > n:
        return Counter()
    c = Counter()
    for S in itertools.combinations(range(n), k):
        c[sum(1 for j in S for i in range(j + 1, n) if i not in S)] += 1
    return c


def shuffle_check(nmax=8):
    tally = Counter()
    for n in range(2, nmax + 1):
        for a in range(1, n):
            bx, by = qbinom(n - 1, a - 1), qbinom(n - 1, a)
            for x in itertools.permutations(range(1, a + 1)):
                for y in itertools.permutations(range(a + 1, n + 1)):
                    gx, gy = Counter(), Counter()
                    for A in itertools.combinations(range(n), a):
                        w, xi, yi = [], 0, 0
                        for i in range(n):
                            if i in A:
                                w.append(x[xi]); xi += 1
                            else:
                                w.append(y[yi]); yi += 1
                        (gx if 0 in A else gy)[comaj(w)] += 1
                    sh = comaj(x) + comaj(y)
                    tally["pairs"] += 1
                    tally["first_from_x"] += gx == Counter({e + sh: c for e, c in bx.items()})
                    tally["first_from_y"] += gy == Counter({e + sh + a: c for e, c in by.items()})
    return dict(tally)


def ht(mu):
    out = {}
    for lam in partitions(sum(mu)):
        c = list(cocharge_kf(lam, mu))
        while c and c[-1] == 0:
            c.pop()
        if c:
            out[lam] = c
    return out


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def trim(d):
    out = {}
    for k, v in d.items():
        v = list(v)
        while v and v[-1] == 0:
            v.pop()
        if v:
            out[k] = v
    return out


def pieri_h(k, lam):
    res = []
    L = list(lam) + [0]

    def rec(i, cur, left):
        if i == len(L):
            if left == 0:
                res.append(tuple(x for x in cur if x))
            return
        hi = L[i] + left if i == 0 else min(L[i - 1], L[i] + left)
        for v in range(L[i], hi + 1):
            rec(i + 1, cur + [v], left - (v - L[i]))
    rec(0, [], k)
    return res


def pieri_check(total=11):
    ok = tot = 0
    for k in range(1, total):
        for u in range(1, total - k + 1):
            lhs = defaultdict(list)
            for lam, c in ht((1,) * u).items():
                for nu in pieri_h(k, lam):
                    lhs[nu] = padd(lhs[nu], [0] * u + c)
            rhs = defaultdict(list)
            for lam, c in ht((k,) + (1,) * u).items():
                rhs[lam] = padd(rhs[lam], c)
            for lam, c in ht((k + 1,) + (1,) * (u - 1)).items():
                rhs[lam] = padd(rhs[lam], padd([0] * u + c, [-x for x in c]))
            tot += 1
            ok += trim(lhs) == trim(rhs)
    return {"cases": tot, "held": ok}


def main() -> None:
    out = {"shuffle_n_le_8": shuffle_check(8), "pieri_k_plus_u_le_11": pieri_check(11)}
    (OUT / "typeD20_lemmas.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
