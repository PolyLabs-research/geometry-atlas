"""Type D, stage 2 (docs/symmetry/typeD-2-predictions.md): characters of the rings of W(D_n) half orbits.

The ring splits over pairs {S, S^c}; each pair piece is gr_F C[Y] with F_d = y_S V_{floor((d-|S|)/2)} + V_{floor((d-n+|S|)/2)},
realised on functions h on the squared points Y (x^S a(y) + x^{S^c} b(y) <-> h = y_S a + c b, c = x_1...x_n on X_D).
  odd:  n odd. The ideal is W(B_n)-stable (S1); the x^S and x^{S^c} components are the pieces of degree = |S| resp. n-|S| mod 2.
        Graded W(B_n)-character from the S_k x S_{n-k}-characters of the components; compared with every exotic row (E1, R1).
  even: n even (and n = 5 as a cross-check). Traces of W(D_n) elements on the pair pieces: g = (eps, sigma) fixing {S, S^c} acts
        by h -> eps^S sigma.h if sigma S = S and by h -> eps^S (y_S / c) sigma.h if sigma S = S^c. Induced to W(B_n) by the class
        data of data/symmetry/exotic_classes.json; mixing of the two components recorded (E2, R2); compared with induced exotic rows.
Exact arithmetic mod a prime. Writes data/symmetry/typeD2.json.
Run: OMP_NUM_THREADS=2 uv run python scripts/typeD_stage2.py odd|even
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_compare import trim  # noqa: E402
from exotic_modules import Space  # noqa: E402
from exotic_proof_2 import PRIMES  # noqa: E402
from ladder3_data import character, partitions, z  # noqa: E402
from typeD_data import Filtration, base_corner_D, d_ring_sets, monomial, squared_points  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
RESULT = OUT / "typeD2.json"
P = PRIMES[0]


def save(section, payload):
    d = json.loads(RESULT.read_text()) if RESULT.exists() else {}
    d[section] = payload
    RESULT.write_text(json.dumps(d, indent=1, default=str))


def name(a, b):
    return "".join(map(str, a)) + "." + "".join(map(str, b))


def parse(nm):
    a, b = nm.split(".")
    return tuple(int(c) for c in a), tuple(int(c) for c in b)


def corner_data(cons):
    x0 = base_corner_D(cons)
    n = len(x0)
    Yp = squared_points(x0)
    c = 1
    for v in x0:
        c *= int(2 * v)                                             # c = prod of the doubled coordinates (signed)
    return n, Yp, c


def pair_filtration(F: Filtration, S, n):
    """Yield (d, space) for the cumulative F_d of the pair {S, S^c}, d = 0, 1, ..., until saturation."""
    k = len(S)
    yS = monomial(F, S)
    sp = Space(F.N, F.p)
    d = 0
    while sp.dim < F.N:
        before = sp.dim
        blocks = []
        if d - k >= 0 and (d - k) % 2 == 0:
            blocks.append(("S", (F.basis((d - k) // 2) * yS) % F.p))
        if d - n + k >= 0 and (d - n + k) % 2 == 0:
            blocks.append(("C", F.basis((d - n + k) // 2)))
        mix = None
        if len(blocks) == 2:                                        # both components at this degree: test for mixing
            new = []
            for _, B in blocks:
                t = Space(F.N, F.p)
                if sp.dim:
                    t.add(sp.E)
                t.add(B)
                new.append(t.dim - before)
            mix = (new[0], new[1])
        for _, B in blocks:
            sp.add(B)
        if mix is not None:
            mix = {"degree": d, "new_S": mix[0], "new_C": mix[1], "new_total": sp.dim - before,
                   "mixing": mix[0] + mix[1] > sp.dim - before}
        yield d, sp, mix
        d += 1
        if d > 4 * n * n + 10:
            raise RuntimeError("no saturation")


def perm_rep(rho, sig, k, n):
    g = list(range(n))
    s = 0
    for part in rho:
        for j in range(part):
            g[s + j] = s + (j + 1) % part
        s += part
    s = k
    for part in sig:
        for j in range(part):
            g[s + j] = s + (j + 1) % part
        s += part
    return g


def point_image(Yp, index, perm):
    moved = np.empty_like(Yp)
    moved[:, perm] = Yp                                             # coordinate i moves to position perm[i]
    return np.array([index[tuple(r)] for r in moved.tolist()])


# ---------------------------------------------------------------- n odd: W(B_n)-characters
def b_character(cons):
    n, Yp, c = corner_data(cons)
    F = Filtration(Yp, P)
    index = {tuple(r): i for i, r in enumerate(Yp.tolist())}
    M = {}
    for k in range(0, (n + 1) // 2):
        S = list(range(k))
        classes = [(rho, sig) for rho in partitions(k) for sig in partitions(n - k)]
        imgs = [point_image(Yp, index, perm_rep(rho, sig, k, n)) for rho, sig in classes]
        prev = [0] * len(classes)
        for d, sp, _ in pair_filtration(F, S, n):
            pv = np.array(sp.piv)
            cur = []
            for img in imgs:
                t = int(sp.E[np.arange(len(sp.piv)), img[pv]].sum() % P) if len(sp.piv) else 0
                cur.append(t if t <= P // 2 else t - P)
            layer = [a - b for a, b in zip(cur, prev)]
            prev = cur
            if not any(layer):
                continue
            comp_S = (d - k) % 2 == 0
            for lam in partitions(k):
                for mu in partitions(n - k):
                    m = sum(character(lam, rho) * character(mu, sig) * t / (z(rho) * z(sig))
                            for (rho, sig), t in zip(classes, layer))
                    mi = round(m)
                    assert abs(m - mi) < 1e-6 and mi >= 0, (cons, k, d, lam, mu, m)
                    if mi:
                        key = name(mu, lam) if comp_S else name(lam, mu)
                        v = M.setdefault(key, [])
                        v.extend([0] * (d + 1 - len(v)))
                        v[d] += mi
    return n, len(Yp), M


def odd() -> None:
    t0 = time.time()
    ex = json.loads((OUT / "exotic_springer.json").read_text())
    res = []
    for n in (3, 5, 7):
        for cons in d_ring_sets(n):
            x0 = base_corner_D(cons)
            sizeY = len(set(itertools.permutations([abs(v) for v in x0])))
            if n == 7 and sizeY > 210:
                continue
            n_, nY, M = b_character(cons)
            g = ex[f"B{n}"]
            names, degs = g["charnames"], g["degrees"]
            total = sum(degs[names.index(k)] * sum(v) for k, v in M.items())
            assert total == nY * 2 ** (n - 1), (cons, total, nY)
            matches = [names[i] for i in range(len(names))
                       if all(trim(g["graded"][i][j]) == trim(M.get(nm, [])) for j, nm in enumerate(names))]
            demicube = all(abs(v) == abs(x0[0]) for v in x0)
            row = {"construction": cons, "Y": nY, "corners": nY * 2 ** (n - 1), "matches": matches,
                   "character": {k: trim(v) for k, v in M.items()}, "demicube": demicube}
            if demicube:
                kk = n // 2
                pred = {name((n - j,), (j,) if j else ()): [0] * j + [1] for j in range(kk + 1)}
                row["E1_lower_half"] = {k: trim(v) for k, v in M.items()} == pred
                row["E1_row"] = name((n - kk,), (kk,)) in matches
            res.append(row)
            print(f"{cons}: |Y|={nY}, matches exotic row(s) {matches}"
                  f"{'  [E1 lower half ' + str(row['E1_lower_half']) + ', row ' + str(row['E1_row']) + ']' if demicube else ''}"
                  f" [{time.time() - t0:.0f}s]", flush=True)
    save("odd", {"rows": res, "seconds": round(time.time() - t0)})


# ---------------------------------------------------------------- n even: W(D_n)-traces, induced to W(B_n)
def signed_perm(Mx):
    """(eps, sigma) with (g x)_i = eps_i x_{sigma^{-1}(i)}, from the matrix of g."""
    n = Mx.shape[0]
    sigma = [0] * n
    eps = [0] * n
    for i in range(n):
        j = int(np.nonzero(Mx[i])[0][0])
        sigma[j] = i
        eps[i] = int(round(Mx[i, j]))
    return eps, sigma


def d_traces(cons, elements):
    """Graded traces of the given W(D_n) elements ((eps, sigma) pairs) on R_{X_D}, through the pair decomposition, and the
    mixing record of every pair."""
    n, Yp, c = corner_data(cons)
    F = Filtration(Yp, P)
    index = {tuple(r): i for i, r in enumerate(Yp.tolist())}
    cinv = pow(c % P, P - 2, P)
    traces = [dict() for _ in elements]
    mixing = []
    reps = []
    for k in range(0, n // 2 + 1):
        for S in itertools.combinations(range(n), k):
            if 2 * k == n and 0 not in S:
                continue                                            # each middle pair once
            reps.append(list(S))
    for S in reps:
        Sset = set(S)
        Sc = [i for i in range(n) if i not in Sset]
        yS = monomial(F, S)
        ops = []
        for idx, (eps, sigma) in enumerate(elements):
            img = set(sigma[i] for i in S)
            if img == Sset:
                mult = None
            elif img == set(Sc):
                mult = (yS * cinv) % P
            else:
                continue
            sign = 1
            for i in S:
                sign *= eps[i]
            inv = [0] * n
            for i in range(n):
                inv[sigma[i]] = i
            # (sigma.h)(y) = h(sigma^{-1} y): (sigma^{-1} y)_j = y_{sigma(j)}
            moved = Yp[:, [sigma[j] for j in range(n)]]
            pre = np.array([index[tuple(r)] for r in moved.tolist()])
            ops.append((idx, sign, mult, pre))
        prev = {idx: 0 for idx, *_ in ops}
        for d, sp, mix in pair_filtration(F, S, n):
            if mix is not None and mix["mixing"]:
                mixing.append({"S": S, **mix})
            if not ops or not sp.piv:
                continue
            pv = np.array(sp.piv)
            rows = np.arange(len(sp.piv))
            for idx, sign, mult, pre in ops:
                vals = sp.E[rows, pre[pv]]
                if mult is not None:
                    vals = (vals * mult[pv]) % P
                t = int(vals.sum() % P) * (1 if sign > 0 else P - 1) % P
                t = t if t <= P // 2 else t - P
                layer = t - prev[idx]
                prev[idx] = t
                if layer:
                    traces[idx][d] = traces[idx].get(d, 0) + layer
    return n, len(Yp), traces, mixing


def even() -> None:
    from exotic_characters import class_matrix
    t0 = time.time()
    cl = json.loads((OUT / "exotic_classes.json").read_text())
    ex = json.loads((OUT / "exotic_springer.json").read_text())
    res = []
    for n in (4, 5, 6):
        C = cl[f"B{n}"]
        tau = np.eye(n)
        tau[n - 1, n - 1] = -1
        elems, meta = [], []
        for ci, nm in enumerate(C["classnames"]):
            Mx = class_matrix(nm, n)
            if round(np.prod([Mx[i, np.nonzero(Mx[i])[0][0]] for i in range(n)])) != 1:
                continue                                            # not in W(D_n)
            for which, Mg in (("g", Mx), ("tgt", tau @ Mx @ tau)):
                elems.append(signed_perm(Mg))
                meta.append((ci, which))
        names = C["charnames"]
        g = ex[f"B{n}"]
        for cons in d_ring_sets(n):
            n_, nY, traces, mixing = d_traces(cons, elems)
            D = max((max(t) for t in traces if t), default=0)
            mult = {}
            for d in range(D + 1):
                for j, nm in enumerate(names):
                    s = 0.0
                    for (ci, which), t in zip(meta, traces):
                        s += t.get(d, 0) * C["irr"][j][ci] / C["centralizers"][ci]
                    m = round(s)
                    assert abs(s - m) < 1e-6 and m >= 0, (cons, d, nm, s)
                    if m:
                        v = mult.setdefault(nm, [])
                        v.extend([0] * (d + 1 - len(v)))
                        v[d] += m
            matches = []
            for i in range(len(names)):
                ok = True
                for j, nm in enumerate(names):
                    a, b = parse(nm)
                    jj = names.index(name(b, a))
                    pred = [0] * max(len(g["graded"][i][j]), len(g["graded"][i][jj]))
                    for e, v in enumerate(g["graded"][i][j]):
                        pred[e] += v
                    for e, v in enumerate(g["graded"][i][jj]):
                        pred[e] += v
                    if trim(pred) != trim(mult.get(nm, [])):
                        ok = False
                        break
                if ok:
                    matches.append(names[i])
            res.append({"construction": cons, "n": n, "Y": nY, "induced_multiplicities": {k: trim(v) for k, v in mult.items()},
                        "matches_induced_row": matches, "mixing_events": mixing, "mixing": bool(mixing)})
            print(f"{cons}: |Y|={nY}: mixing {'YES (' + str(len(mixing)) + ')' if mixing else 'no'}; induced rows matching: {matches}"
                  f" [{time.time() - t0:.0f}s]", flush=True)
    save("even", {"rows": res, "seconds": round(time.time() - t0)})


if __name__ == "__main__":
    {"odd": odd, "even": even}[sys.argv[1]]()
