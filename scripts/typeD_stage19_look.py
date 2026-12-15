"""Type D, stage 19, the look (docs/symmetry/typeD-19-predictions.md): the rules tried on n <= 7 before registration, with their
scores. Capped at n <= 7 on purpose: n >= 8 is the registered test (scripts/typeD_stage19.py).

Copies of the bottom = bitableaux (T'; T'') of shape (alpha; beta), content nu (Liu-Shoji, Theorem 3.12). Reading A: w(T') w(T''),
each tableau read row by row from the bottom row up; degree |beta| + 2(n(nu) - charge). Reading B: w(T'') w(T').
Rows of the table:
  ungraded  Achar-Henderson's weights g^xi_{theta;psi}(s), solved from the exotic rows, at s = 1, against coordinate subspaces
            containing v (compositions a <= nu with a_j >= h_j for every essential part (j, h_j) of xi's vector)
  columns   split the reading word into standard subwords (charge-style or mirrored); a column can be D if its letter 1 / some
            letter / its top letter is outside; level = partition of the D-able columns' lengths
  first     "at least xi_1 ones outside" (reading A): first-block orbits and the others
  later     one-part orbits in a later block j, condition on letter j: readings A and B; then block j's letter moved first and the
            content sorted back by Lascoux-Schuetzenberger reflections
  level     the registered rule: L(T) = join over heads j of xi^(j, nu_j - N_j(T)); and L2 (consistency)
Writes data/symmetry/typeD19_look.json.
Run: .venv/bin/python scripts/typeD_stage19_look.py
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
from exotic_proof_2 import kt_matrix, ptrim, solve_upper  # noqa: E402
from ladder3_data import charge, reading_word, ssyt  # noqa: E402
from typeD_stage14 import load_tables, partitions, xi_list  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
NMAX_LOOK = 7


def n_of(p):
    return sum(i * x for i, x in enumerate(p))


@lru_cache(maxsize=None)
def tabs(shape, content):
    if not shape:
        return ((),) if not any(content) else ()
    return tuple(tuple(tuple(r) for r in T) for T in ssyt(tuple(shape), tuple(content)))


def bitableaux(content):
    """(alpha, beta, outside word, sign word, outside content) for every bitableau of the given content (letters 1..L)."""
    for a in itertools.product(*[range(p + 1) for p in content]):
        b = tuple(p - x for p, x in zip(content, a))
        for al in (partitions(sum(a)) if sum(a) else [()]):
            TA = tabs(al, a)
            if not TA:
                continue
            for be in (partitions(sum(b)) if sum(b) else [()]):
                for T1 in TA:
                    for T2 in tabs(be, b):
                        w1 = reading_word([list(r) for r in T1]) if T1 else []
                        w2 = reading_word([list(r) for r in T2]) if T2 else []
                        yield al, be, w1, w2, a


def sigma(w, i):
    """Lascoux-Schuetzenberger reflection on the letters i, i+1: cancel bracketed pairs (i+1 ... i); the rest i^r (i+1)^s
    becomes i^s (i+1)^r."""
    pos = [k for k, a in enumerate(w) if a in (i, i + 1)]
    sub = [w[k] for k in pos]
    stack, paired = [], set()
    for t, a in enumerate(sub):
        if a == i + 1:
            stack.append(t)
        elif stack:
            paired.add(stack.pop())
            paired.add(t)
    free = [t for t in range(len(sub)) if t not in paired]
    r = sum(1 for t in free if sub[t] == i)
    new = [i] * (len(free) - r) + [i + 1] * r
    w = list(w)
    for t, val in zip(free, new):
        w[pos[t]] = val
    return w


def sort_content(w, L):
    """apply reflections (first descent in the letter counts each time) until the content is a partition."""
    w = list(w)
    for _ in range(L * L + 1):
        cnt = [w.count(k) for k in range(1, L + 1)]
        bad = [k for k in range(L - 1) if cnt[k] < cnt[k + 1]]
        if not bad:
            return w
        w = sigma(w, bad[0] + 1)
    raise RuntimeError("content did not sort")


def essential(nu, xi):
    """the vector's parts for the orbit xi: (block, order h, depth d), Pareto-maximal (larger order, smaller depth), ties -> first."""
    L = len(nu)
    h = list(xi) + [0] * (L - len(xi))
    d = [nu[i] - h[i] for i in range(L)]
    return [(j, h[j], d[j]) for j in range(L) if h[j] and not any(
        i != j and h[i] and h[i] >= h[j] and d[i] <= d[j] and ((h[i], d[i]) != (h[j], d[j]) or i < j) for i in range(L))]


def heads(nu):
    return [j for j in range(len(nu)) if j == 0 or nu[j] < nu[j - 1]]


def xi_jd(nu, j, d):
    return tuple(max(min(nu[i], nu[j]) - d, 0) for i in range(len(nu)))


def N_direct(w, nout, j):
    """N_j: apply sigma_{j-1}, ..., sigma_1 (0-based block j -> letters j, ..., 2) and count the 1s among the first nout letters."""
    for i in range(j, 0, -1):
        w = sigma(w, i)
    return sum(1 for a in w[:nout] if a == 1)


def solve_g(row, n):
    """Achar-Henderson's weights from an exotic row: K~_{(a;b),xi}(t) = t^{|b|} sum g(t^2) K~_{a theta}(t^2) K~_{b psi}(t^2)."""
    out = {}
    for k in range(n + 1):
        pa, A = kt_matrix(n - k)
        pb, B = kt_matrix(k)
        F = []
        for al in pa:
            r = []
            for be in pb:
                co = {d: c for (chi, d), c in row.items() if chi == (al, be)}
                assert all((d - k) % 2 == 0 and d >= k for d in co)
                top = max(co, default=-1)
                r.append(ptrim([co.get(d, 0) for d in range(k, top + 1, 2)]))
            F.append(r)
        Gp = solve_upper(pa, A, F)
        GT = solve_upper(pb, B, [list(x) for x in zip(*Gp)])
        G = [list(x) for x in zip(*GT)]
        for i, th in enumerate(pa):
            for j, ps in enumerate(pb):
                g = ptrim(G[i][j])
                if g:
                    out[(th, ps)] = g
    return out


def srt(a):
    return tuple(sorted((x for x in a if x), reverse=True))


def split_columns(word, mode):
    idx = list(range(len(word)))
    out = []
    while idx:
        n = len(idx)
        top = max(word[i] for i in idx)
        k = (max if mode == "L" else min)(t for t in range(n) if word[idx[t]] == 1)
        chosen = [k]
        for r in range(2, top + 1):
            found = None
            for step in range(1, n + 1):
                j = (k - step) % n if mode == "L" else (k + step) % n
                if word[idx[j]] == r:
                    found = j
                    break
            if found is None:
                break
            chosen.append(found)
            k = found
        out.append([idx[t] for t in chosen])
        cs = set(chosen)
        idx = [idx[t] for t in range(n) if t not in cs]
    return out


def ge(lev, xi):
    lev = list(lev) + [0] * 20
    return all(e <= lev[i] for i, e in enumerate(xi))


def main() -> None:
    t0 = time.time()
    tables, _ = load_tables()
    score = defaultdict(Counter)
    l2 = Counter()
    nj_agree = Counter()
    for n in range(3, NMAX_LOOK + 1):
        tab = tables[n]
        for nu in partitions(n):
            nn, L = n_of(nu), len(nu)
            X = xi_list(nu)
            rows = {xi: tab.row(xi) for xi in X}
            cps = []          # (chi, degree A, degree B, outside content a, word A, nout)
            for al, be, w1, w2, a in bitableaux(nu):
                cps.append(((al, be), sum(be) + 2 * (nn - charge(w1 + w2)), sum(be) + 2 * (nn - charge(w2 + w1)), a,
                            tuple(w1 + w2), len(w1), tuple(w2 + w1), len(w2)))
            # N_j both ways
            Nmap = defaultdict(dict)
            for c in cps:
                Nmap[(c[0], c[4])][0] = c[3][0]
            for j in heads(nu)[1:]:
                mu = (nu[j],) + nu[:j] + nu[j + 1:]
                for al, be, w1, w2, a in bitableaux(mu):
                    ws = tuple(sort_content(w1 + w2, L))
                    key = ((al, be), ws)
                    assert key in Nmap and j not in Nmap[key], (nu, j)
                    Nmap[key][j] = a[0]
            for (chi, w), Nj in Nmap.items():
                for j in heads(nu)[1:]:
                    nj_agree[N_direct(list(w), sum(chi[0]), j) == Nj[j]] += 1
            level = {}
            for key, Nj in Nmap.items():
                lev = [0] * L
                for j in heads(nu):
                    lev = [max(p, q) for p, q in zip(lev, xi_jd(nu, j, nu[j] - Nj[j]))]
                level[key] = tuple(lev)
                for j in heads(nu):
                    for d in range(nu[j] + 1):
                        l2[(Nj[j] >= nu[j] - d) == ge(level[key], xi_jd(nu, j, d))] += 1
            colvar = {}
            for conv in "AB":
                for mode in "LR":
                    for crit in ("one", "any", "top"):
                        levs = []
                        for c in cps:
                            if conv == "A":
                                w, cut = c[4], c[5]                  # outside word first: positions < len(w(T'))
                                outside = (lambda p, cut=cut: p < cut)
                            else:
                                w, cut = c[6], c[7]                  # sign word first: positions >= len(w(T''))
                                outside = (lambda p, cut=cut: p >= cut)
                            cols = []
                            for sub in split_columns(list(w), mode):
                                o = [outside(p) for p in sub]
                                if (o[0] if crit == "one" else any(o) if crit == "any" else o[-1]):
                                    cols.append(len(sub))
                            cols.sort(reverse=True)
                            levs.append(tuple(sum(1 for x in cols if x > i) for i in range(cols[0])) if cols else ())
                        colvar[f"{conv}-{mode}-{crit}"] = levs
            for xi in X:
                row = rows[xi]
                E = essential(nu, xi[0])
                where = "bottom" if not E else "first" if (len(E) == 1 and E[0][0] == 0) else "later" if len(E) == 1 else "several"
                g = solve_g(row, n)
                cnt = Counter()
                for a in itertools.product(*[range(p + 1) for p in nu]):
                    if all(a[j] >= h for j, h, _ in E):
                        cnt[(srt(a), srt([p - x for p, x in zip(nu, a)]))] += 1
                score[f"ungraded-{'several' if where == 'several' else 'one-or-none'}"][
                    all(sum(g.get(k, [])) == cnt.get(k, 0) for k in set(g) | set(cnt))] += 1
                for name, levs in colvar.items():
                    ix = 1 if name.startswith("A") else 2
                    pred = Counter((c[0], c[ix]) for c, lv in zip(cps, levs) if ge(lv, xi[0]))
                    score[f"columns-{name}"][dict(pred) == row] += 1
                if where != "bottom":
                    h1 = xi[0][0]
                    pred = Counter((c[0], c[1]) for c in cps if c[3][0] >= h1)
                    score[f"first-rule-on-{'first' if where == 'first' else 'others'}"][dict(pred) == row] += 1
                if where == "later":
                    j, h, _ = E[0]
                    for r, ix in (("A", 1), ("B", 2)):
                        pred = Counter((c[0], c[ix]) for c in cps if c[3][j] >= h)
                        score[f"later-letter-j-reading-{r}"][dict(pred) == row] += 1
                    mu = (nu[j],) + nu[:j] + nu[j + 1:]
                    pred = Counter()
                    for al, be, w1, w2, a in bitableaux(mu):
                        if a[0] >= h:
                            pred[((al, be), sum(be) + 2 * (nn - charge(sort_content(w1 + w2, L))))] += 1
                    score["later-moved-first-reflections"][dict(pred) == row] += 1
                deg = {(c[0], c[4]): c[1] for c in cps}
                pred = Counter((key[0], deg[key]) for key, lev in level.items() if ge(lev, xi[0]))
                score["level-rule"][dict(pred) == row] += 1
    res = {k: {"right": v[True], "orbits": v[True] + v[False]} for k, v in sorted(score.items())}
    cols = {k: v for k, v in res.items() if k.startswith("columns-")}
    out = {"range": f"3 <= n <= {NMAX_LOOK}", "scores": res,
           "columns_best": max(v["right"] for v in cols.values()),
           "L2_consistency": {"held": l2[True], "copies_x_depths": l2[True] + l2[False]},
           "N_direct_equals_enumeration": {"agree": nj_agree[True], "cases": nj_agree[True] + nj_agree[False]},
           "seconds": round(time.time() - t0, 1)}
    (OUT / "typeD19_look.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
