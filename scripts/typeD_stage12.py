"""Type D, stage 12 (docs/symmetry/typeD-12-predictions.md): checks for the proof of the two-row level formula.

Z1: Step 2's construction, run explicitly (two-row nu, n <= 8, every label, every xi allowed by the formula): F is nonzero, lies in
    the closure H^xi, and spans exactly S^beta x S^alpha under S_k x S_{n-k}.
Z2: the combinatorial facts on stage 10's labels (n <= 12).
Z3: Step 1's bound: every constituent of the span of every type-product of every xi (two-row nu, n <= 6) satisfies the three
    inequalities.
Reduced form throughout: sign set S = {0..k-1}, polynomials in y. Exact arithmetic mod 2^26 - 5.
Writes data/symmetry/typeD12.json.
Run: OMP_NUM_THREADS=1 uv run python scripts/typeD_stage12.py
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_modules import Space, close_under, matmul_modp, monos, to_vec  # noqa: E402
from typeD_stage3 import candidates  # noqa: E402
from typeD_stage5 import closure_spaces  # noqa: E402
from typeD_stage8 import P  # noqa: E402
from typeD_stage10 import perm_inv_fast, table  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def pad(p):
    return tuple(p) + (0,) * (2 - len(p))


# ---------------------------------------------------------------- sparse polynomials in y (exponent tuples), Fraction coefficients
def pmul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            out[e] = out.get(e, 0) + ca * cb
    return {e: c for e, c in out.items() if c}


def padd(a, b):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0) + c
    return {e: c for e, c in out.items() if c}


def lin(n, terms):
    """linear form sum c * y_i from [(i, c)]."""
    out = {}
    for i, c in terms:
        e = [0] * n
        e[i] = 1
        out[tuple(e)] = out.get(tuple(e), 0) + c
    return out


def one(n):
    return {tuple([0] * n): 1}


def elem(n, vars_, j):
    """elementary symmetric polynomial e_j in the given variables."""
    out = {}
    for comb in itertools.combinations(vars_, j):
        e = [0] * n
        for v in comb:
            e[v] = 1
        out[tuple(e)] = 1
    return out if out else ({} if j else one(n))


def to_modp_vec(poly, n, e):
    den = 1
    for c in poly.values():
        den = den * Fraction(c).denominator // math.gcd(den, Fraction(c).denominator)
    ints = {m: int(Fraction(c) * den) % P for m, c in poly.items()}
    return to_vec(ints, n, e, P)


def span_character(v, n, k, e):
    """S_k x S_{n-k}-character {(beta on S, alpha on S^c): m} of the span of the vector v at y-degree e."""
    sp = Space(len(monos(n, e)[0]), P)
    front = sp.add(v[None, :])
    gens = [(c, c + 1) for c in range(k - 1)] + [(c, c + 1) for c in range(k, n - 1)]
    close_under(sp, front, gens, n, e)
    irreps, reps, T = table(n, k)
    piv = np.array(sp.piv)
    rows = np.arange(len(piv))
    tr = []
    for g in reps:
        t = int(sp.E[rows, perm_inv_fast(n, e, g)[piv]].sum() % P)
        tr.append(t if t <= P // 2 else t - P)
    m = T @ np.array(tr, dtype=float)
    out = {}
    for (lam, mu), x in zip(irreps, m):
        mi = round(x)
        assert abs(x - mi) < 1e-6 and mi >= 0
        if mi:
            out[(tuple(lam), tuple(mu))] = mi                   # lam on S (beta), mu on S^c (alpha)
    return out


def member(v, sp):
    if sp is None:
        return not np.any(v)
    r = (v - matmul_modp(v[None, sp.piv], sp.E, P)[0]) % P if len(sp.piv) else v
    return not np.any(r % P)


def inequalities(nu, lam, alpha, beta, e):
    a, b = nu
    L1, L2 = lam
    M1, M2 = a - L1, b - L2
    al, be = pad(alpha), pad(beta)
    t = b - e
    return M2 >= be[1] and L2 <= al[1] + t and M1 >= be[0] - t


# ---------------------------------------------------------------- Z1: the construction
def construct(nu, lam, alpha, beta, e):
    """the polynomial F of Step 2 for xi = (lam'; nu - lam'), or None if the counts are infeasible."""
    a, b = nu
    n = a + b
    L1, L2 = lam
    M1, M2 = a - L1, b - L2
    al, be = pad(alpha), pad(beta)
    k = be[0] + be[1]
    u = e - al[1] - be[1]
    D = max(0, al[1] - L2)
    slack = (M1 + M2) + L2 - be[0] - be[1] - al[1] - u
    x = min(D, slack)
    xr = D - x                                                 # S1 pairs resolved to an outside difference
    yp = al[1] - D                                             # lambda' pairs kept as outside differences
    Bmu = M2 - be[1] - x - xr - u
    Blam = L2 - yp
    need = be[0] - be[1] - xr - u                              # further free coordinates in S
    if min(u, x, xr, yp, Bmu, Blam, need) < 0 or need > 2 * Bmu + Blam + (M1 - M2):
        return None
    # fill the free S coordinates: Q2 (2 each), Q1, then Q1', then mu' singletons inside
    q2 = min(Bmu, need // 2)
    rest = need - 2 * q2
    q1 = min(Bmu - q2, rest)
    rest -= q1
    q1p = min(Blam, rest)
    rest -= q1p
    m_in = rest
    if m_in > M1 - M2:
        return None
    S = iter(range(k))
    C = iter(range(k, n))
    g = one(n)
    pool_S, pool_c = [], []
    for _ in range(be[1]):                                     # P2: a difference inside S
        i, j = next(S), next(S)
        g = pmul(g, lin(n, [(i, 1), (j, -1)]))
    unresolved = []
    for _ in range(u):                                         # S1 left unresolved: (3 y_out - y_in)
        i, o = next(S), next(C)
        unresolved.append((o, i))
        pool_S.append(i)
        pool_c.append(o)
    resolved = []
    for _ in range(xr):                                        # S1 resolved against a free outside partner (chosen below)
        i, o = next(S), next(C)
        resolved.append(o)
        pool_S.append(i)
    for _ in range(q2):
        pool_S += [next(S), next(S)]
    for _ in range(q1):
        pool_S.append(next(S))
        pool_c.append(next(C))                                 # the other coordinate of the broken pair, outside and free
    for _ in range(q1p):
        pool_S.append(next(S))
        pool_c.append(next(C))
    for _ in range(m_in):
        pool_S.append(next(S))
    for _ in range(x):                                         # P0: a mu' pair outside, as a difference
        i, j = next(C), next(C)
        g = pmul(g, lin(n, [(i, 1), (j, -1)]))
    for _ in range(yp):                                        # P0': a lambda' pair outside, as a difference
        i, j = next(C), next(C)
        g = pmul(g, lin(n, [(i, 1), (j, -1)]))
    others = list(C)                                           # remaining outside coordinates: free
    pool_c += others
    for o in resolved:                                         # partner: any free outside coordinate not used yet
        gpart = next(v for v in pool_c if v not in [w for w, _ in unresolved])
        pool_c.remove(gpart)
        g = pmul(g, lin(n, [(o, 1), (gpart, -1)]))
    assert next(S, None) is None
    assert len(pool_S) == be[0] - be[1] and len(pool_c) == al[0] - al[1], (nu, lam, alpha, beta, e, len(pool_S), len(pool_c))
    mS, mc = len(pool_S), len(pool_c)
    sym = {}
    for jj in range(u + 1):
        if jj > mc or u - jj > mS:
            continue
        coef = Fraction(math.comb(u, jj) * 3 ** jj * (-1) ** (u - jj), math.comb(mc, jj) * math.comb(mS, u - jj))
        term = pmul(elem(n, pool_c, jj), elem(n, pool_S, u - jj))
        sym = padd(sym, {m: c * coef for m, c in term.items()})
    return pmul(g, sym), k


def z1():
    t0 = time.time()
    lab = json.loads((OUT / "typeD10.json").read_text())["per_nu"]
    tested, bad, infeasible = 0, [], []
    for tag, r in lab.items():
        nu = tuple(r["nu"])
        n = sum(nu)
        if n > 8:
            continue
        X = sorted(candidates(nu))
        closures = {x: closure_spaces(x, n, P) for x in X}
        for L in r["labels"]:
            alpha, beta, e = tuple(L["alpha"]), tuple(L["beta"]), L["k"]
            for x in X:
                lam = pad(x[0])
                if not inequalities(nu, lam, alpha, beta, e):
                    continue
                tested += 1
                res = construct(nu, lam, alpha, beta, e)
                if res is None:
                    infeasible.append([tag, alpha, beta, e, lam])
                    continue
                F, k = res
                v = to_modp_vec(F, n, e)
                nonzero = bool(np.any(v))
                inside = member(v, closures[x].get((k, e)))
                ch = span_character(v, n, k, e) if nonzero else {}
                exact = ch == {(beta, alpha): 1}
                if not (nonzero and inside and exact):
                    bad.append([tag, alpha, beta, e, lam, nonzero, inside, {str(kk): vv for kk, vv in ch.items()}])
        print(f"Z1 nu={nu}: cases so far {tested}, failures {len(bad)}, infeasible {len(infeasible)} [{time.time() - t0:.0f}s]",
              flush=True)
    return {"cases": tested, "failures": bad[:10], "infeasible": infeasible[:10],
            "held": tested > 0 and not bad and not infeasible, "seconds": round(time.time() - t0)}


# ---------------------------------------------------------------- Z2: combinatorial facts
def z2():
    lab = json.loads((OUT / "typeD10.json").read_text())["per_nu"]
    count, bad = 0, []
    for tag, r in lab.items():
        nu = tuple(r["nu"])
        X = [pad(x[0]) for x in candidates(nu)]
        for L in r["labels"]:
            count += 1
            al, be, e = pad(L["alpha"]), pad(L["beta"]), L["k"]
            u = e - al[1] - be[1]
            ok = u >= 0 and u <= be[0] - be[1] and u <= al[0] - al[1]
            for lam in X:
                if inequalities(nu, lam, L["alpha"], L["beta"], e) and not lam[0] <= al[0]:
                    ok = False
            if not ok:
                bad.append([tag, L["alpha"], L["beta"], e])
    return {"labels": count, "failures": bad[:10], "held": count == 3563 and not bad}


# ---------------------------------------------------------------- Z3: Step 1's bound on type-products
def z3():
    t0 = time.time()
    count, bad = 0, []
    for n in range(2, 7):
        for b in range(1, n // 2 + 1):
            a = n - b
            nu = (a, b)
            for xi in candidates(nu):
                L1, L2 = pad(xi[0])
                M1, M2 = a - L1, b - L2
                mu_choices = ["P2", "S1", "P0", "Q2", "Q1", "Q0"]
                lam_choices = ["P0'", "Q1'", "Q0'"]
                for mc in itertools.combinations_with_replacement(mu_choices, M2):
                    for lc in itertools.combinations_with_replacement(lam_choices, L2):
                        for m_in in range(M1 - M2 + 1):
                            k = (2 * (mc.count("P2") + mc.count("Q2")) + mc.count("S1") + mc.count("Q1")
                                 + lc.count("Q1'") + m_in)
                            e = sum(c in ("P2", "S1", "P0") for c in mc) + lc.count("P0'")
                            t = b - e
                            S = iter(range(k))
                            C = iter(range(k, n))
                            g = one(n)
                            for c in mc:
                                if c == "P2":
                                    i, j = next(S), next(S)
                                    g = pmul(g, lin(n, [(i, 1), (j, -1)]))
                                elif c == "S1":
                                    i, o = next(S), next(C)
                                    g = pmul(g, lin(n, [(o, 3), (i, -1)]))
                                elif c == "P0":
                                    i, j = next(C), next(C)
                                    g = pmul(g, lin(n, [(i, 1), (j, -1)]))
                                elif c == "Q2":
                                    next(S), next(S)
                                elif c == "Q1":
                                    next(S), next(C)
                                else:
                                    next(C), next(C)
                            for c in lc:
                                if c == "P0'":
                                    i, j = next(C), next(C)
                                    g = pmul(g, lin(n, [(i, 1), (j, -1)]))
                                elif c == "Q1'":
                                    next(S), next(C)
                                else:
                                    next(C), next(C)
                            v = to_modp_vec(g, n, e)
                            ch = span_character(v, n, k, e)
                            count += 1
                            for (beta, alpha) in ch:
                                al, be = pad(alpha), pad(beta)
                                if len(alpha) > 2 or len(beta) > 2 or not (M2 >= be[1] and L2 <= al[1] + t and M1 >= be[0] - t):
                                    bad.append([list(nu), list(xi[0]), list(mc), list(lc), m_in, list(beta), list(alpha)])
    return {"type_products": count, "failures": bad[:10], "held": count > 0 and not bad, "seconds": round(time.time() - t0)}


def main() -> None:
    out = {"Z2": z2()}
    print("Z2", {k: v for k, v in out["Z2"].items() if k != "failures"}, flush=True)
    out["Z3"] = z3()
    print("Z3", {k: v for k, v in out["Z3"].items() if k != "failures"}, out["Z3"]["failures"][:2], flush=True)
    out["Z1"] = z1()
    print("Z1", {k: v for k, v in out["Z1"].items() if k not in ("failures", "infeasible")}, out["Z1"]["failures"][:2],
          out["Z1"]["infeasible"][:2], flush=True)
    (OUT / "typeD12.json").write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
