"""Type D, stage 8 (docs/symmetry/typeD-8-predictions.md): the graded pieces G_xi = H^xi / (sum over covers) of the lattice Xi(nu).

Characters are computed directly from the closures (traces of S_k x S_{n-k} class representatives on each piece (k, e) of the
reduced form, then Clifford theory), without Kato's theorem and without distributivity.
P1: ch H^xi = the exotic row of xi.
P2: ch G_{xi*}(q) = q^{|lam'|-|mu'|} (eps x ch G_xi)(q), xi* = (mu'; lam').
P3: dim G at the bottom = dim G at the top = 2^{n - nu_1} n! / prod nu_i!.
R1-R3: the pieces, multiplicity-freeness, Hilbert series.
Domain: nu |- n, 2 <= n <= 8, |Y| <= 420 (47 nu, 338 orbits). One prime (2^26 - 5) for the traces.
Writes data/symmetry/typeD8.json.
Run: OMP_NUM_THREADS=1 uv run python scripts/typeD_stage8.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_compare import trim  # noqa: E402
from exotic_modules import monos  # noqa: E402
from exotic_proof_2 import PRIMES  # noqa: E402
from ladder3_data import character as _character, partitions, z  # noqa: E402
from typeD_stage2 import name, perm_rep  # noqa: E402
from typeD_stage3 import candidates, rows_source  # noqa: E402
from typeD_stage5 import closure_spaces, copy_space  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
P = PRIMES[0]
character = lru_cache(maxsize=None)(_character)


def domain():
    out = []
    for n in range(2, 9):
        for nu in partitions(n):
            if math.factorial(n) // math.prod(math.factorial(v) for v in nu) <= 420:
                out.append(tuple(nu))
    return out


@lru_cache(maxsize=None)
def mono_perm_inv(n, e, g):
    """for the variable permutation g (variable a -> g[a]): Pinv with (g.v)[j] = v[Pinv[j]] on degree-e monomials."""
    ms, idx = monos(n, e)
    Pm = np.empty(len(ms), dtype=np.int64)
    for i, m in enumerate(ms):
        mm = [0] * n
        for a in range(n):
            mm[g[a]] = m[a]
        Pm[i] = idx[tuple(mm)]
    Pinv = np.empty_like(Pm)
    Pinv[Pm] = np.arange(len(Pm))
    return Pinv


def b_char(nodes, n):
    """graded W(B_n)-character {(name, degree): multiplicity} of a W-stable space given by its pieces {(k, e): Space}."""
    out = {}
    for (k, e), sp in nodes.items():
        if not sp.dim:
            continue
        classes = [(rho, sig) for rho in partitions(k) for sig in partitions(n - k)]
        piv = np.array(sp.piv)
        tr = []
        for rho, sig in classes:
            g = tuple(perm_rep(rho, sig, k, n))
            Pinv = mono_perm_inv(n, e, g)
            t = int(sp.E[np.arange(len(piv)), Pinv[piv]].sum() % P)
            tr.append(t if t <= P // 2 else t - P)
        for lam in partitions(k):                    # on S: the sign part
            for mu in partitions(n - k):             # on S^c
                m = sum(character(lam, rho) * character(mu, sig) * t / (z(rho) * z(sig)) for (rho, sig), t in zip(classes, tr))
                mi = round(m)
                assert abs(m - mi) < 1e-6 and mi >= 0, (k, e, lam, mu, m)
                if mi:
                    key = (name(mu, lam), k + 2 * e)
                    out[key] = out.get(key, 0) + mi
    return out


def char_sub(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) - v
    return {k: v for k, v in out.items() if v}


def as_lists(ch):
    out = {}
    for (nm, d), m in ch.items():
        v = out.setdefault(nm, [])
        v.extend([0] * (d + 1 - len(v)))
        v[d] += m
    return {k: out[k] for k in sorted(out)}


def swap_name(nm):
    a, b = nm.split(".")
    return b + "." + a


def main() -> None:
    t0 = time.time()
    res = {}
    rows_cache = {}
    p1_bad, p2_bad, p3_bad, count = [], [], [], 0
    for nu in domain():
        n = sum(nu)
        if n not in rows_cache:
            rows_cache[n] = rows_source(n) if n >= 3 else (None, None)      # amendment A1: stored rows start at B3
        names, graded = rows_cache[n]
        X = sorted(candidates(nu))
        L = len(nu)
        al = {x: tuple(x[0]) + (0,) * (L - len(x[0])) for x in X}
        le = lambda a, b: all(p <= q for p, q in zip(a, b))  # noqa: E731
        covers = {x: [y for y in X if y != x and le(al[x], al[y]) and
                      not any(w not in (x, y) and le(al[x], al[w]) and le(al[w], al[y]) for w in X)] for x in X}
        sp = {x: closure_spaces(x, n, P) for x in X}
        chH = {x: b_char(sp[x], n) for x in X}
        chG = {}
        for x in X:
            if not covers[x]:
                chG[x] = chH[x]
                continue
            keys = set().union(*[set(sp[y]) for y in covers[x]])
            summ = {}
            for key in keys:
                have = [sp[y][key] for y in covers[x] if key in sp[y]]
                t = copy_space(have[0])
                for s in have[1:]:
                    t.add(s.E)
                summ[key] = t
            chG[x] = char_sub(chH[x], b_char(summ, n))
        per = {}
        for x in X:
            count += 1
            nm = name(*x)
            # P1: the exotic row of x, as {(character, degree): multiplicity}
            if names is None:
                p1 = None
            else:
                i = names.index(nm)
                row = {(names[j], d): v for j in range(len(names)) for d, v in enumerate(trim(graded[i][j])) if v}
                p1 = row == chH[x]
                if not p1:
                    p1_bad.append([str(nu), nm])
            # P2: the swap twist
            xs = (x[1], x[0])
            s = sum(x[0]) - sum(x[1])
            tw = {(swap_name(k), d + s): v for (k, d), v in chG[x].items()}
            p2 = tw == chG[xs]
            if not p2:
                p2_bad.append([str(nu), nm, name(*xs)])
            dimG = sum(v * dim_of(k, n) for (k, _), v in chG[x].items())
            hsG = {}
            for (k, d), v in chG[x].items():
                hsG[d] = hsG.get(d, 0) + v * dim_of(k, n)
            negative = any(v < 0 for v in chG[x].values())
            per[nm] = {"lam_aligned": al[x], "covers": [name(*y) for y in covers[x]], "P1": p1, "P2": p2,
                       "G": as_lists(chG[x]), "G_negative": negative, "G_dim": dimG,
                       "G_hilbert": [hsG.get(d, 0) for d in range(max(hsG) + 1)] if hsG else [],
                       "G_multiplicity_free": all(v == 1 for v in chG[x].values()),
                       "H_dim": sum(v * dim_of(k, n) for (k, _), v in chH[x].items())}
        bottom, top = name((), tuple(nu)), name(tuple(nu), ())
        want = 2 ** (n - nu[0]) * math.factorial(n) // math.prod(math.factorial(v) for v in nu)
        p3 = per[bottom]["G_dim"] == per[top]["G_dim"] == want
        if not p3:
            p3_bad.append([str(nu), per[bottom]["G_dim"], per[top]["G_dim"], want])
        res[".".join(map(str, nu))] = {"nu": nu, "orbits": len(X), "P3": p3, "pieces": per}
        print(f"nu={nu} orbits {len(X)}: P1 {sum(bool(v['P1']) for v in per.values())}/{len(X)}, "
              f"P2 {sum(v['P2'] for v in per.values())}/{len(X)}, P3 {p3}, multiplicity-free "
              f"{sum(v['G_multiplicity_free'] for v in per.values())}/{len(X)} [{time.time() - t0:.0f}s]", flush=True)
    summ = {"nu": len(res), "orbits": count, "P1_failures": p1_bad, "P2_failures": p2_bad, "P3_failures": p3_bad,
            "P1_checked": sum(1 for r in res.values() for v in r["pieces"].values() if v["P1"] is not None),
            "P1": count == 338 and not p1_bad and
                  sum(1 for r in res.values() for v in r["pieces"].values() if v["P1"] is not None) == 333, "P2": count == 338 and not p2_bad, "P3": len(res) == 47 and not p3_bad,
            "G_negative_anywhere": any(v["G_negative"] for r in res.values() for v in r["pieces"].values()),
            "multiplicity_free": sum(v["G_multiplicity_free"] for r in res.values() for v in r["pieces"].values()),
            "seconds": round(time.time() - t0)}
    print(json.dumps(summ, indent=1), flush=True)
    (OUT / "typeD8.json").write_text(json.dumps({"summary": summ, "per_nu": res}, indent=1, default=str))


@lru_cache(maxsize=None)
def dim_of(nm, n):
    """dimension of chi^(alpha;beta) of W(B_n): C(n, |beta|) f^alpha f^beta."""
    a, b = nm.split(".")
    alpha = tuple(int(c) for c in a)
    beta = tuple(int(c) for c in b)
    f = lambda p: character(p, (1,) * sum(p)) if p else 1  # noqa: E731
    return math.comb(n, sum(beta)) * f(alpha) * f(beta)


if __name__ == "__main__":
    main()
