"""Type D, stage 5 (docs/symmetry/typeD-5-predictions.md): the join rule out of sample, its subspace form, and levelness.

J1: ch R_XD = sum_{S nonempty in M(nu)} (-1)^{|S|-1} row(join S), for 32 new odd ring sets: n = 9 ties with 504 < |Y| <= 2520, and
    every odd ring set with n = 11 and |Y| <= 1320.
J2: for every pair xi != eta in M(nu), for the 22 tie nu (12 old, 10 new): H^xi ∩ H^eta = H^{xi v eta} (the join lies in both, and
    dim(H^xi + H^eta) = dim H^xi + dim H^eta - dim H^{xi v eta} in every piece (k, e)), modulo both primes.
J3: for the 32 ring sets, the closure of (+)_{xi' in M(nu)} V^{xi'} has the ring's dimension in every piece (k, e).
Steps (each writes its own file in data/symmetry, so `ring` and `closures` can run side by side):
  plan       the B11 rows J1 needs                         -> typeD5_b11_selection.json
  selfcheck  the changed code against stage 4's results    (prints; must pass before the full run)
  ring       per ring set: pieces Q[(k, e)] and character  -> typeD5_ring.json
  closures   per nu and prime: closures, J2, J3's sums      -> typeD5_closures.json
  gate       B11 rows: the script's checks, and rows (∅; ν) against part 2's closed form  -> typeD5_gate.json
  judge      J1, J2, J3, R1, R2                            -> typeD5.json
B11 rows: julia scripts/exotic_rows_modp.jl data/symmetry/exotic_rows_b11_sel.json 11 0 selrows
          data/symmetry/typeD5_b11_selection.json 11
Run: OMP_NUM_THREADS=2 uv run python scripts/typeD_stage5.py STEP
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
from exotic_modules import (Space, apply_deriv, close_under, columns_of, monos, specht, theta_diag,  # noqa: E402
                            to_vec)
from exotic_proof_2 import PRIMES  # noqa: E402
from functools import lru_cache  # noqa: E402

from ladder3_data import character as _character, partitions, z  # noqa: E402
from typeD_data import base_corner_D, d_ring_sets, monomial, squared_points  # noqa: E402
from typeD_stage2 import name, perm_rep  # noqa: E402
from typeD_stage3 import b_val, n_of, rows_source, rule  # noqa: E402
from typeD_stage4 import join  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
P = PRIMES[0]
B11_ROWS = OUT / "exotic_rows_b11_sel.json"
character = lru_cache(maxsize=None)(_character)        # symmetric-group characters, reused across degrees
SELECTION = OUT / "typeD5_b11_selection.json"


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=1, default=str))


# ---------------------------------------------------------------- the sets
def nu_fast(cons):
    from collections import Counter
    return tuple(sorted(Counter(abs(v) for v in base_corner_D(cons)).values(), reverse=True))


def size_fast(nu):
    return math.factorial(sum(nu)) // math.prod(math.factorial(v) for v in nu)


def j1_set():
    out = []
    for n, lo, hi, ties_only in ((9, 504, 2520, True), (11, 0, 1320, False)):
        for cons in d_ring_sets(n):
            nu = nu_fast(cons)
            if not (lo < size_fast(nu) <= hi):
                continue
            if ties_only and len(rule(nu)[2]) < 2:
                continue
            out.append(cons)
    return out


OLD_TIE_NU = [(4, 1), (5, 2), (4, 2, 1), (6, 1), (5, 1, 1), (6, 3), (8, 1), (7, 1, 1), (6, 1, 1, 1), (7, 2), (6, 2, 1), (5, 3, 1)]


def closure_nus():
    """the 12 old tie nu, then the nu of J1's set (10 new tie nu and the n = 11 singles (11), (6,5)), smallest first."""
    new = sorted({nu_fast(c) for c in j1_set()}, key=lambda nu: (sum(nu), size_fast(nu)))
    return OLD_TIE_NU + new


def subsets(M):
    for s in range(1, len(M) + 1):
        for S in itertools.combinations(M, s):
            yield s, S


def plan() -> None:
    cs = j1_set()
    sel = set()
    for cons in cs:
        nu = nu_fast(cons)
        _, _, M = rule(nu)
        if sum(nu) == 11:
            for _, S in subsets(M):
                sel.add(join(nu, S))
    dump(SELECTION, {"B11": [[list(a), list(b)] for a, b in sorted(sel)]})
    tie_nu = [nu for nu in closure_nus() if len(rule(nu)[2]) >= 2]
    pairs = sum(math.comb(len(rule(nu)[2]), 2) for nu in tie_nu)
    print(f"J1 ring sets: {len(cs)} (n = 9: {sum(c.startswith('D9') for c in cs)}, n = 11: {sum(c.startswith('D11') for c in cs)}); "
          f"B11 rows selected: {len(sel)}; closure nu: {len(closure_nus())}, tie nu {len(tie_nu)}, pairs {pairs}", flush=True)


# ---------------------------------------------------------------- the ring (same spaces as stage 2, faster)
def distinct_perms_sorted(vals):
    """all distinct permutations of vals in lexicographic order (= sorted(set(itertools.permutations(vals))))."""
    a = sorted(vals)
    n = len(a)
    while True:
        yield tuple(a)
        i = n - 2
        while i >= 0 and a[i] >= a[i + 1]:
            i -= 1
        if i < 0:
            return
        j = n - 1
        while a[j] <= a[i]:
            j -= 1
        a[i], a[j] = a[j], a[i]
        a[i + 1:] = reversed(a[i + 1:])


def squared_points_fast(x0):
    sq = tuple(int(4 * v * v) for v in x0)
    return np.array(list(distinct_perms_sorted(sq)), dtype=np.int64)


class FiltrationDelta:
    """V_e (polynomials of degree <= e on the points) kept as the rows added at each step e; same spaces as typeD_data.Filtration."""

    def __init__(self, Pts: np.ndarray, p: int):
        self.p, self.N, self.n = p, len(Pts), Pts.shape[1]
        self.Y = [Pts[:, i] % p for i in range(self.n)]
        sp = Space(self.N, p)
        new = sp.add(np.ones((1, self.N), dtype=np.int64))
        self.delta = [new.copy()]
        while sp.dim < self.N:
            new = sp.add(np.vstack([(new * yi) % p for yi in self.Y]))
            if new.shape[0] == 0:
                raise RuntimeError("stalled")
            self.delta.append(new.copy())
        self.top = len(self.delta) - 1


def pair_filtration_delta(F: FiltrationDelta, S, n):
    """the cumulative F_d = y_S V_{(d-k)/2} + V_{(d-n+k)/2} of the pair {S, S^c}, adding only each layer's new rows."""
    k = len(S)
    yS = monomial(F, S)
    sp = Space(F.N, F.p)
    d = 0
    while sp.dim < F.N:
        if d - k >= 0 and (d - k) % 2 == 0 and (d - k) // 2 <= F.top:
            sp.add((F.delta[(d - k) // 2] * yS) % F.p)
        if d - n + k >= 0 and (d - n + k) % 2 == 0 and (d - n + k) // 2 <= F.top:
            sp.add(F.delta[(d - n + k) // 2])
        yield d, sp
        d += 1
        if d > 4 * n * n + 10:
            raise RuntimeError("no saturation")


def ring_data(cons):
    """pieces Q[(k, e)] (as stage 4's ring_Q) and the graded W(B_n)-character (as stage 2's b_character), for n odd."""
    x0 = base_corner_D(cons)
    n = len(x0)
    Yp = squared_points_fast(x0)
    F = FiltrationDelta(Yp, P)
    index = {tuple(r): i for i, r in enumerate(Yp.tolist())}
    ch, Q = {}, {}
    for k in range(0, (n + 1) // 2):
        classes = [(rho, sig) for rho in partitions(k) for sig in partitions(n - k)]
        imgs = []
        for rho, sig in classes:
            perm = perm_rep(rho, sig, k, n)
            moved = np.empty_like(Yp)
            moved[:, perm] = Yp
            imgs.append(np.array([index[tuple(r)] for r in moved.tolist()]))
        prev, prev_dim = [0] * len(classes), 0
        for d, sp in pair_filtration_delta(F, list(range(k)), n):
            g = sp.dim - prev_dim
            prev_dim = sp.dim
            if g:
                key = (k, (d - k) // 2) if (d - k) % 2 == 0 else (n - k, (d - n + k) // 2)
                Q[key] = Q.get(key, 0) + g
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
                        v = ch.setdefault(key, [])
                        v.extend([0] * (d + 1 - len(v)))
                        v[d] += mi
    return n, len(Yp), Q, ch


# ---------------------------------------------------------------- closures (as stage 4, keeping the spaces)
def gen_vector(xi, n, p):
    lam, mu = xi
    k0 = sum(mu)
    e0 = n_of(lam) + n_of(mu)
    h = {tuple([0] * n): 1}
    for cols in (columns_of(mu, list(range(k0))), columns_of(lam, list(range(k0, n)))):
        part = specht(cols, n, p)
        new = {}
        for m1, c1 in h.items():
            for m2, c2 in part.items():
                key = tuple(a + c for a, c in zip(m1, m2))
                new[key] = (new.get(key, 0) + c1 * c2) % p
        h = {m: c for m, c in new.items() if c}
    return k0, e0, to_vec(h, n, e0, p)


def closure_spaces(xi, n, p):
    """the harmonics H^xi = D(V^xi) in the reduced form: {(k, e): Space of D_[k],e}."""
    k0, e0, v = gen_vector(xi, n, p)
    nodes, fresh = {}, {}

    def node(k, e):
        if (k, e) not in nodes:
            nodes[(k, e)] = Space(len(monos(n, e)[0]), p)
            fresh[(k, e)] = []
        return nodes[(k, e)]

    node(k0, e0)
    fresh[(k0, e0)].append(v[None, :])
    for d in range(k0 + 2 * e0, -1, -1):
        for k in range(n + 1):
            if (d - k) % 2 or d < k or (k, (d - k) // 2) not in nodes:
                continue
            e = (d - k) // 2
            sp = nodes[(k, e)]
            gens_ = [(c, c + 1) for c in range(k - 1)] + [(c, c + 1) for c in range(k, n - 1)]
            front = sp.add(np.vstack(fresh[(k, e)])) if fresh[(k, e)] else np.zeros((0, sp.N), dtype=np.int64)
            close_under(sp, front, gens_, n, e)
            fresh[(k, e)] = []
            if sp.dim == 0:
                continue
            if k < n and e >= 1:
                node(k + 1, e - 1)
                fresh[(k + 1, e - 1)].append(apply_deriv(sp.E, n, e, k, p))
            if k >= 1:
                node(k - 1, e)
                fresh[(k - 1, e)].append((sp.E * theta_diag(n, e, k - 1)) % p)
    return {key: sp for key, sp in nodes.items() if sp.dim}


def copy_space(sp):
    c = Space(sp.N, sp.p)
    c.E = sp.E.copy()
    c.piv = list(sp.piv)
    return c


def sum_dims(spaces_list, n):
    keys = set().union(*[set(s) for s in spaces_list])
    out = {}
    for key in keys:
        have = [s[key] for s in spaces_list if key in s]
        t = copy_space(have[0])
        for sp in have[1:]:
            t.add(sp.E)
        out[key] = t.dim
    return out


def key_str(key):
    return f"{key[0]},{key[1]}"


def closures() -> None:
    path = OUT / "typeD5_closures.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    t0 = time.time()
    for nu in closure_nus():
        tag = ".".join(map(str, nu))
        if tag in res:
            continue
        n = sum(nu)
        _, best, M = rule(nu)
        pairs = list(itertools.combinations(M, 2))
        rec = {"nu": nu, "M": [name(*x) for x in M], "per_prime": {}}
        for p in PRIMES:
            t1 = time.time()
            sp = {}
            for xi in M + [join(nu, pr) for pr in pairs]:
                if xi not in sp:
                    sp[xi] = closure_spaces(xi, n, p)
            prs = []
            for xi, eta in pairs:
                j = join(nu, [xi, eta])
                A, B, J = sp[xi], sp[eta], sp[j]
                sums = sum_dims([A, B], n)
                contain_A = contain_B = True
                dim_ok = True
                for key in set(A) | set(B) | set(J):
                    dA = A[key].dim if key in A else 0
                    dB = B[key].dim if key in B else 0
                    dJ = J[key].dim if key in J else 0
                    if dA + dB - sums.get(key, 0) != dJ:
                        dim_ok = False
                    if key in J:
                        for X, flag in ((A, "A"), (B, "B")):
                            if key not in X:
                                ok = False
                            else:
                                t = copy_space(X[key])
                                t.add(J[key].E)
                                ok = t.dim == X[key].dim
                            if not ok:
                                if flag == "A":
                                    contain_A = False
                                else:
                                    contain_B = False
                prs.append({"pair": [name(*xi), name(*eta)], "join": name(*j), "join_in_first": contain_A,
                            "join_in_second": contain_B, "dimension_identity": dim_ok,
                            "J2": contain_A and contain_B and dim_ok,
                            "dims": {nm: {key_str(k): s.dim for k, s in sorted(X.items())}
                                     for nm, X in ((name(*xi), A), (name(*eta), B), (name(*j), J))}})
            top_sum = sum_dims([sp[xi] for xi in M], n)
            rec["per_prime"][str(p)] = {"pairs": prs, "M_sum_dims": {key_str(k): v for k, v in sorted(top_sum.items())},
                                        "seconds": round(time.time() - t1)}
            del sp
            print(f"nu={nu} p={p} M={rec['M']}: pairs J2 {[x['J2'] for x in prs]} [{time.time() - t1:.0f}s, "
                  f"total {time.time() - t0:.0f}s]", flush=True)
        a, b = (rec["per_prime"][str(p)] for p in PRIMES)
        rec["primes_agree"] = (a["M_sum_dims"] == b["M_sum_dims"] and
                               [(x["dims"], x["J2"]) for x in a["pairs"]] == [(x["dims"], x["J2"]) for x in b["pairs"]])
        res[tag] = rec
        dump(path, res)


# ---------------------------------------------------------------- steps
def selfcheck() -> None:
    """the changed code (fast points, delta filtrations, kept closures, chunked products) against stage 4's recorded results."""
    from typeD_stage2 import b_character
    from typeD_stage4 import closure_dims_multi, ring_Q
    t0 = time.time()
    ok = True
    x = [0, 3, 1, 1]
    assert np.array_equal(squared_points_fast(x), squared_points(x))
    rec2 = {r["construction"]: r["character"] for r in json.loads((OUT / "typeD2.json").read_text())["odd"]["rows"]}
    rec4 = {r["construction"]: r for r in json.loads((OUT / "typeD4.json").read_text())["rows"]}
    norm = lambda c: {k: trim(v) for k, v in c.items() if trim(v)}  # noqa: E731
    for cons in ("D5:10010", "D7:0001110", "D7:0011010", "D9:000001010", "D9:000011010"):
        x0 = base_corner_D(cons)
        same_pts = np.array_equal(squared_points_fast(x0), squared_points(x0))
        n, nY, Q, ch = ring_data(cons)
        _, _, Q_old = ring_Q(cons)
        _, _, ch_old = b_character(cons)
        same_ch = norm(ch) == norm(ch_old) and (cons not in rec2 or norm(ch) == norm(rec2[cons]))
        nu = nu_fast(cons)
        _, _, M = rule(nu)
        cl_new = sum_dims([closure_spaces(xi, n, P) for xi in M], n)
        cl_old = closure_dims_multi(M, n, P)
        total = sum(v * math.comb(n, k) for (k, _), v in cl_new.items())
        same_cl = cl_new == cl_old == Q and total == rec4[cons]["closure_dim"] == rec4[cons]["ring_dim"]
        good = same_pts and Q == Q_old and same_ch and same_cl
        ok &= good
        print(f"{cons}: points {same_pts}, Q {Q == Q_old}, character {same_ch} (recorded stage 2: {cons in rec2}), "
              f"closure {same_cl} (total {total} vs stage 4 {rec4[cons]['closure_dim']}) [{time.time() - t0:.0f}s]", flush=True)
    print("SELFCHECK", "PASSED" if ok else "FAILED", flush=True)


def ring() -> None:
    path = OUT / "typeD5_ring.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    t0 = time.time()
    cs = sorted(j1_set(), key=lambda c: (size_fast(nu_fast(c)), c))
    for cons in cs:
        if cons in res:
            continue
        t1 = time.time()
        n, nY, Q, ch = ring_data(cons)
        res[cons] = {"nu": nu_fast(cons), "Y": nY, "Q": {key_str(k): v for k, v in sorted(Q.items())},
                     "character": {k: trim(v) for k, v in sorted(ch.items()) if trim(v)},
                     "dim": sum(v * math.comb(n, k) for (k, _), v in Q.items()), "seconds": round(time.time() - t1)}
        assert res[cons]["dim"] == nY * 2 ** (n - 1), (cons, res[cons]["dim"])
        dump(path, res)
        print(f"{cons} nu={res[cons]['nu']} |Y|={nY}: ring done [{time.time() - t1:.0f}s, total {time.time() - t0:.0f}s]",
              flush=True)


def gate() -> None:
    from exotic_proof import t1
    d = json.loads(B11_ROWS.read_text())["B11"]
    rec = d["record"]
    params = [(tuple(p[0]), tuple(p[1])) for p in d["params"]]
    bad = []
    for key, row in sorted(d["rows"].items()):
        nu = tuple(int(x) for x in key.split(","))
        for j, (alpha, beta) in enumerate(params):
            if trim(row[j]) != trim(t1(nu, alpha, beta)):
                bad.append((key, name(alpha, beta)))
    sel = json.loads(SELECTION.read_text())["B11"]
    out = {"check_failures": rec["check_failures"], "polynomial_nonneg": d["polynomial_nonneg"],
           "skipped_points": rec["skipped_points"], "rows_empty_nu": len(d["rows"]), "closed_form_mismatches": len(bad),
           "first_mismatches": bad[:5], "selected": len(d["selected"]), "selected_wanted": len(sel),
           "selected_missing": d["selected_missing"], "seconds_julia": rec["seconds_total"]}
    out["passed"] = (out["check_failures"] == 0 and out["polynomial_nonneg"] and out["rows_empty_nu"] == 56 and not bad
                     and out["selected_missing"] == 0 and out["selected"] == len(sel))
    dump(OUT / "typeD5_gate.json", out)
    print("GATE", "PASSED" if out["passed"] else "FAILED", out, flush=True)


def rows_for(n):
    """names (character order) and a dict name -> graded row over the characters."""
    if n == 9:
        names, graded = rows_source(9)
        return names, {names[i]: graded[i] for i in range(len(names))}
    d = json.loads(B11_ROWS.read_text())["B11"]
    names = [name(tuple(p[0]), tuple(p[1])) for p in d["params"]]
    assert len(set(names)) == len(names), "names collide"
    rows = {}
    for key, row in d["selected"].items():
        a, b = key.split("|")
        rows[name(tuple(int(x) for x in a.split(",") if x), tuple(int(x) for x in b.split(",") if x))] = row
    return names, rows


def judge() -> None:
    ringd = json.loads((OUT / "typeD5_ring.json").read_text())
    cl = json.loads((OUT / "typeD5_closures.json").read_text())
    gatep = OUT / "typeD5_gate.json"
    gate_ok = gatep.exists() and json.loads(gatep.read_text())["passed"]
    out = {"J1": [], "J2": [], "J3": [], "R1": {}, "R2": []}
    cache = {}
    for cons in sorted(ringd, key=lambda c: (len(c), c)):
        r = ringd[cons]
        nu = tuple(r["nu"])
        n = sum(nu)
        _, best, M = rule(nu)
        if n == 11 and not gate_ok:
            out["J1"].append({"construction": cons, "nu": nu, "judged": False})
            continue
        if n not in cache:
            cache[n] = rows_for(n)
        names, rows = cache[n]
        assert set(r["character"]) <= set(names), (cons, set(r["character"]) - set(names))
        pred, terms = {}, {}
        for s, S in subsets(M):
            xi = name(*join(nu, S))
            terms[xi] = terms.get(xi, 0) + (-1) ** (s - 1)
        for xi, c in terms.items():
            if not c:
                continue
            for j, nm in enumerate(names):
                v = pred.setdefault(nm, [])
                for e, x in enumerate(rows[xi][j]):
                    v.extend([0] * (e + 1 - len(v)))
                    v[e] += c * x
        diff = {}
        for nm in names:
            a, b = trim(r["character"].get(nm, [])), trim(pred.get(nm, []))
            if a != b:
                L = max(len(a), len(b))
                diff[nm] = [(a[e] if e < len(a) else 0) - (b[e] if e < len(b) else 0) for e in range(L)]
        top_ok = True                                   # each row of M: chi^xi alone in the top degree b(xi), once
        for xi in M:
            row = [trim(v) for v in rows[name(*xi)]]
            at_top = [(names[j], v[-1]) for j, v in enumerate(row) if len(v) - 1 >= b_val(*xi)]
            top_ok &= at_top == [(name(*xi), 1)] and len(row[names.index(name(*xi))]) - 1 == b_val(*xi)
        out["J1"].append({"construction": cons, "nu": nu, "M": [name(*x) for x in M], "terms": {k: v for k, v in terms.items() if v},
                          "judged": True, "J1": not diff, "rows_of_M_top_is_q_b": top_ok})
        if diff:
            out["R2"].append({"construction": cons, "nu": nu, "difference_first": dict(list(diff.items())[:10])})
        out["R1"].setdefault(".".join(map(str, nu)), []).append(json.dumps(r["character"], sort_keys=True))
        # J3
        c = cl[".".join(map(str, nu))]
        dims = [c["per_prime"][str(p)]["M_sum_dims"] for p in PRIMES]
        out["J3"].append({"construction": cons, "nu": nu, "J3": dims[0] == dims[1] == r["Q"],
                          "primes_agree": dims[0] == dims[1]})
    for tag, c in cl.items():
        a = c["per_prime"][str(PRIMES[0])]["pairs"]
        for x in a:
            out["J2"].append({"nu": c["nu"], "pair": x["pair"], "join": x["join"], "J2": x["J2"] and c["primes_agree"],
                              "join_in_both": x["join_in_first"] and x["join_in_second"],
                              "dimension_identity": x["dimension_identity"], "primes_agree": c["primes_agree"],
                              "old_nu": tuple(c["nu"]) in [tuple(v) for v in OLD_TIE_NU]})
    out["R1"] = {k: len(set(v)) == 1 for k, v in out["R1"].items()}
    j1 = [x for x in out["J1"] if x["judged"]]
    summ = {"J1_judged": len(j1), "J1_held": sum(x["J1"] for x in j1), "J1_not_judged": len(out["J1"]) - len(j1),
            "J1": len(j1) == 32 and all(x["J1"] for x in j1),
            "J2_pairs": len(out["J2"]), "J2_held": sum(x["J2"] for x in out["J2"]),
            "J2": len(out["J2"]) == 42 and all(x["J2"] for x in out["J2"]),
            "J3_ring_sets": len(out["J3"]), "J3_held": sum(x["J3"] for x in out["J3"]),
            "J3": len(out["J3"]) == 32 and all(x["J3"] for x in out["J3"]),
            "R1_same_character_per_nu": out["R1"], "gate": gate_ok}
    out["summary"] = summ
    dump(OUT / "typeD5.json", out)
    print(json.dumps(summ, indent=1), flush=True)


if __name__ == "__main__":
    {"plan": plan, "selfcheck": selfcheck, "ring": ring, "closures": closures, "gate": gate, "judge": judge}[sys.argv[1]]()
