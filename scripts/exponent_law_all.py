"""The exponent law for every Wythoffian polytope: checks Z1-Z5 of docs/symmetry/exponent-law-all-predictions.md.

Every nonempty ring set of E6, E7, E8, F4, H3, H4 (482), of A_r and B_r (r = 3..9) and of D_r (r = 4..9) (3,020), with equal ring
values and unit weights. Nothing is built but small orbits: exact arithmetic in K = Q, Q(sqrt2), Q(sqrt5) in the coordinates
xt_i = <x, n_i>, with the machinery of scripts/exponent_law_certify.py.
  Z1: gradients at x0 of power sums over small orbits (degrees = the group's degrees), each summed over the diagram symmetries
      H_R that keep the ring set, reach min(#H-even exponents <= t, r') for every t <= e_r'.
  Z2/Z4: p* = eigenvector of the smallest eigenvalue of S D (D = diag 2 m_i) on the H-fixed subspace, as a column of
      adj(tI - M_H) in K[t]; each layer's new directions h give q(t) = a(t)^T S^-1 h; gcd(q, charpoly) = 1, or an exact Sturm
      count, proves the layer carries energy.
  Z3: comparison with data/symmetry/exponent_law_certificates.json for catalogue shapes.
  Z5: type A, p* against the first nontrivial eigenvector of the weighted path (weights mu_b mu_{b+1}, masses mu_b).
Writes data/symmetry/exponent_law_all.json. Single process.
Run: uv run python scripts/exponent_law_all.py            (everything)
     uv run python scripts/exponent_law_all.py H3 F4      (some groups, no file written)
"""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import scipy.linalg as sl

sys.path.insert(0, str(Path(__file__).resolve().parent))
import exponent_law_certify as E  # noqa: E402
from ladder_predict import automorphisms, even_exponents, orbits as ring_orbit_count  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry/exponent_law_all.json"
ORBIT_CAP = 2500
GROUPS = ["H3", "F4", "H4", "E6", "E7", "E8"] + [f"A{r}" for r in range(3, 10)] + [f"B{r}" for r in range(3, 10)] + \
         [f"D{r}" for r in range(4, 10)]


def orbit_capped(start, C, cap):
    d = len(C)
    seen = {tuple(start)}
    out = [tuple(start)]
    i = 0
    while i < len(out):
        x = out[i]
        for s in range(d):
            xi2 = x[s] * 2
            if xi2.iszero():
                continue
            y = tuple(x[j] - xi2 * C[s][j] for j in range(d))
            if y not in seen:
                seen.add(y)
                out.append(y)
                if len(out) > cap:
                    return None
        i += 1
    return out


def witness_orbits(group: str, C) -> list[list[tuple]]:
    rank = len(C)
    weight = lambda i: [E.ONE if j == i else E.ZERO for j in range(rank)]      # noqa: E731
    normal = lambda i: [C[i][j] for j in range(rank)]                          # noqa: E731
    kind = group[0]
    if kind == "A":
        cand = [weight(0), weight(1)]                        # omega_1, omega_2 (the table's A_n is the path 1..n)
    elif kind == "B":
        cand = [weight(rank - 1), normal(1)]                 # table node n = Bourbaki omega_1 (+-e_j); long roots
    elif kind == "D":
        cand = [weight(0), weight(rank - 2), weight(rank - 1)]   # Bourbaki order: omega_1 (+-e_j) and the two half-spins
    else:
        cand = [weight(i) for i in range(rank)] + [normal(i) for i in range(rank)]
    out, keys = [], set()
    for v in cand:
        O = orbit_capped(v, C, ORBIT_CAP)
        if O is None:
            continue
        k = frozenset(O)
        if k not in keys:
            keys.add(k)
            out.append(O)
    return out


def symmetrize(w, R, aut_r):
    """Sum of the images of a c-vector (indexed by R) under the diagram symmetries keeping R."""
    pos = {node: k for k, node in enumerate(R)}
    out = [E.ZERO] * len(R)
    for p in aut_r:
        for k, node in enumerate(R):
            img = p[node] - 1                                # p is 1-based: p[i-1] = image of node i
            out[pos[img]] = out[pos[img]] + w[k]
    return out


def certify_set(group, bits, C, Gm, edges, orbs, degrees, exps, aut) -> dict:
    d = len(C)
    R = [i for i, ch in enumerate(bits) if ch == "1"]
    J = [i for i in range(d) if i not in R]
    aut_r = [p for p in aut if {p[i] - 1 for i in R} == set(R)]
    r_prime = ring_orbit_count({i + 1 for i in R}, aut_r)
    ev = even_exponents(group, exps, aut_r)
    if ev is None:                                           # F4 with a flip-symmetric ring set: 6 odd, 8 even (X3)
        ev = [1, 7]
    top = ev[r_prime - 1]
    x0 = [E.ONE if i in R else E.ZERO for i in range(d)]
    # m_i: kind-i edges at x0 = size of the W_J-orbit of s_i x0
    m = {}
    for i in R:
        y = [x0[j] - x0[i] * 2 * C[i][j] for j in range(d)]
        m[i] = len(E.orbit(y, C, J))
    Sinv = [[Gm[i][j] for j in R] for i in R]
    S = E.inverse(Sinv)
    M = [[S[a][b] * (2 * m[R[b]]) for b in range(len(R))] for a in range(len(R))]
    # witnesses at the group's degrees <= top + 1
    gx0 = [sum((Gm[i][j] * x0[j] for j in range(d)), E.ZERO) for i in range(d)]
    degs = sorted({g for g in degrees if 2 <= g <= top + 1})
    wit = {}
    for O in orbs:
        acc = {g: [E.ZERO] * len(R) for g in degs}
        for y in O:
            s = sum((y[i] * gx0[i] for i in range(d)), E.ZERO)
            if s.iszero():
                continue
            pw, k = E.ONE, 0
            for g in degs:
                while k < g - 1:
                    pw = pw * s
                    k += 1
                vec = acc[g]
                for kk, i in enumerate(R):
                    if not y[i].iszero():
                        vec[kk] = vec[kk] + pw * y[i]
        for g in degs:
            wit.setdefault(g - 1, []).append(symmetrize(acc[g], R, aut_r))
    dims, expected = [], []
    for t in range(1, top + 1):
        vecs = [v for tt in range(1, t + 1) for v in wit.get(tt, [])]
        dims.append(E.rank(vecs) if vecs else 0)
        expected.append(min(sum(1 for e in ev if e <= t), r_prime))
    z1 = dims == expected
    # X2 on the H-fixed subspace
    orbs_r, seen = [], set()
    for i in R:
        if i in seen:
            continue
        orb = sorted({p[i] - 1 for p in aut_r})
        seen |= set(orb)
        orbs_r.append(orb)
    Emat = [[E.ONE if R[k] in orb else E.ZERO for orb in orbs_r] for k in range(len(R))]
    ME = E.matmul(M, Emat)
    MH = [[ME[R.index(orbs_r[o][0])][c] for c in range(len(orbs_r))] for o in range(len(orbs_r))]
    chi, Bs = E.charpoly_adj(MH)
    n = len(orbs_r)
    acolH = [[E.ZERO] * n for _ in range(n)]
    for k, Bk in enumerate(Bs):
        deg = n - 1 - k
        for i in range(n):
            acolH[i][deg] = acolH[i][deg] + Bk[i][0]
    acol = [[sum((Emat[k][o] * acolH[o][deg] for o in range(n)), E.ZERO) for deg in range(n)] for k in range(len(R))]
    Mf = np.array([[float(x) for x in row] for row in M])
    evals, evecs = np.linalg.eig(Mf)
    mu_star = float(min(evals.real))
    lo, hi = Fr(mu_star) - Fr(1, 10 ** 6), Fr(mu_star) + Fr(1, 10 ** 6)
    isolated = E.sturm_count(chi, Fr(-10 ** 9), lo) == 0 and E.sturm_count(chi, lo, hi) == 1
    nR = len(R)
    lay, ortho, prev = [], [], 0
    for t in range(1, top + 1):
        if dims[t - 1] == prev:
            continue
        new = []
        for v in [v for tt in range(1, t + 1) for v in wit.get(tt, [])]:
            w = v[:]
            for u in ortho + new:
                c = E.ip(u, w, Sinv) / E.ip(u, u, Sinv)
                w = [a - c * b for a, b in zip(w, u)]
            if any(not x.iszero() for x in w):
                new.append(w)
            if len(ortho) + len(new) == dims[t - 1]:
                break
        ok, info, margin = False, [], 0.0
        for h in new:
            Sh = [sum((Sinv[i][j] * h[j] for j in range(nR)), E.ZERO) for i in range(nR)]
            q = E.ptrim([sum((acol[i][deg] * Sh[i] for i in range(nR)), E.ZERO) for deg in range(n)])
            if not q:
                info.append("q = 0")
                continue
            # how far from an accidental zero: |q(mu*)| / (|a(mu*)| |Sh|), in floating point
            qv = sum(float(c) * mu_star ** k for k, c in enumerate(q))
            av = np.array([sum(float(acol[i][deg]) * mu_star ** deg for deg in range(n)) for i in range(nR)])
            shv = np.array([float(x) for x in Sh])
            margin = max(margin, abs(qv) / (np.linalg.norm(av) * np.linalg.norm(shv) + 1e-300))
            g = E.pgcd(q, chi)
            if len(g) == 1:
                ok = True
                info.append("gcd 1")
            else:
                exact = isolated and E.sturm_count(g, lo, hi) == 0
                info.append(f"gcd degree {len(g) - 1}; Sturm: mu* {'is not' if exact else 'MAY BE'} a root")
                ok = ok or exact
        lay.append({"layer": t, "new_directions": len(new), "positive": ok, "tests": info, "margin": margin})
        ortho += new
        prev = dims[t - 1]
    z2 = all(L["positive"] for L in lay) and [L["layer"] for L in lay] == sorted(set(ev[:r_prime])) and isolated
    out = {"group": group, "rings": bits, "r_prime": r_prime, "even_exponents_used": ev[:r_prime], "witness_dims": dims,
           "expected_dims": expected, "Z1": z1, "layers": lay, "Z2": z2, "isolated": isolated,
           "m": {str(i + 1): m[i] for i in R}}
    if group[0] == "A":
        out["typeA"] = type_a(d, R, M, evals, evecs)
    return out


def type_a(rank: int, R: list[int], M, evals, evecs) -> dict:
    """Z5: p* from S D against the weighted path; and phi's coefficients on the discrete orthogonal polynomials."""
    n = rank + 1
    idx = [i + 1 for i in R]                                  # 1-based ring nodes, increasing
    cuts = [0] + idx + [n]
    mu = np.array([cuts[b + 1] - cuts[b] for b in range(len(cuts) - 1)], dtype=float)
    ell = len(mu)
    Lw = np.zeros((ell, ell))
    for b in range(ell - 1):
        w = mu[b] * mu[b + 1]
        Lw[b, b] += w
        Lw[b + 1, b + 1] += w
        Lw[b, b + 1] -= w
        Lw[b + 1, b] -= w
    vals, vecs = sl.eigh(Lw, np.diag(mu))
    phi = vecs[:, 1]
    # p* from S D: coefficients on omega_{i_k}; block b value = sum_{k >= b} coef_k (minus a constant)
    k = int(np.argmin(evals.real))
    coef = np.real(evecs[:, k])
    psd = np.array([coef[b:].sum() for b in range(ell - 1)] + [0.0])

    def norm(v):
        v = v - (mu * v).sum() / mu.sum()
        return v / np.sqrt((mu * v * v).sum())

    a, b = norm(phi), norm(psd)
    err = float(min(np.abs(a - b).max(), np.abs(a + b).max()))
    # discrete orthogonal polynomials on nodes 1..ell (weights mu), leading coefficient positive
    nodes = np.arange(1, ell + 1, dtype=float)
    Q = []
    for deg in range(ell):
        v = nodes ** deg
        for q in Q:
            v = v - (mu * v * q).sum() / (mu * q * q).sum() * q
        Q.append(v)
    a = a if a[-1] > a[0] else -a                             # orient phi increasing along the blocks
    c = [float((mu * a * q).sum() / np.sqrt((mu * q * q).sum())) for q in Q[1:]]
    return {"mu": [int(x) for x in mu], "z5_err": err, "coeffs": c, "signs": "".join("+" if x > 1e-12 else ("-" if x < -1e-12 else "0") for x in c)}


def main() -> None:
    only = set(sys.argv[1:])
    t0 = time.time()
    meta = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    old = {r["construction"]: r for r in json.loads((ROOT / "data/symmetry/exponent_law_certificates.json").read_text())["shapes"]}
    results, timing = [], {}
    for g in GROUPS:
        if only and g not in only:
            continue
        tg = time.time()
        E.setfield(E.field_of(g))
        row = meta[g]
        edges = [tuple(int(v) for v in e) for e in (json.loads(row["edges"]) if isinstance(row["edges"], str) else row["edges"])]
        rank = int(row["rank"])
        C = E.gram(rank, edges)
        Gm = E.inverse(C)
        degrees = [int(x) for x in (json.loads(row["degrees"]) if isinstance(row["degrees"], str) else row["degrees"])]
        exps = sorted(int(x) for x in (json.loads(row["exponents"]) if isinstance(row["exponents"], str) else row["exponents"]))
        orbs = witness_orbits(g, C)
        aut = automorphisms(rank, edges)
        sizes = [len(O) for O in orbs]
        count = 0
        for mask in range(1, 2 ** rank):
            bits = "".join("1" if mask >> i & 1 else "0" for i in range(rank))
            r = certify_set(g, bits, C, Gm, edges, orbs, degrees, exps, aut)
            r["orbit_sizes"] = sizes
            key = f"{g}:{bits}"
            if key in old:
                o = old[key]
                r["Z3"] = {"catalogue": o["shape"], "X1": o["X1"], "X2": o["X2"],
                           "same_layers": [L["layer"] for L in o["layers"]] == [L["layer"] for L in r["layers"]],
                           "agree": o["X1"] and o["X2"] == r["Z2"] and r["Z1"] and
                                    [L["layer"] for L in o["layers"]] == [L["layer"] for L in r["layers"]]}
            results.append(r)
            count += 1
        timing[g] = round(time.time() - tg, 1)
        bad = [r["rings"] for r in results if r["group"] == g and not (r["Z1"] and r["Z2"])]
        print(f"{g}: {count} ring sets, orbits {sizes}, failures {bad[:8]}{'...' if len(bad) > 8 else ''}, "
              f"{timing[g]}s [{time.time() - t0:.0f}s]", flush=True)
    exc = [r for r in results if r["group"][0] in "EFH"]
    cla = [r for r in results if r["group"][0] in "ABD"]
    z3 = [r for r in results if "Z3" in r]
    ta = [r for r in results if "typeA" in r]
    summary = {
        "exceptional": {"ring_sets": len(exc), "Z1_failures": [f"{r['group']}:{r['rings']}" for r in exc if not r["Z1"]],
                        "Z2_failures": [f"{r['group']}:{r['rings']}" for r in exc if not r["Z2"]]},
        "classical": {"ring_sets": len(cla), "Z1_failures": [f"{r['group']}:{r['rings']}" for r in cla if not r["Z1"]],
                      "Z4_failures": [f"{r['group']}:{r['rings']}" for r in cla if not r["Z2"]]},
        "Z3": {"catalogue_shapes": len(z3), "disagree": [f"{r['group']}:{r['rings']}" for r in z3 if not r["Z3"]["agree"]]},
        "Z5": {"type_A": len(ta), "worst_error": max((r["typeA"]["z5_err"] for r in ta), default=None)},
        "gcd_fallbacks": sum(1 for r in results for L in r["layers"] for t in L["tests"] if t.startswith("gcd degree")),
        "smallest_margin": min((L["margin"] for r in results for L in r["layers"]), default=None),
        "type_A_sign_patterns": sorted({r["typeA"]["signs"] for r in ta}),
        "timing": timing, "seconds": round(time.time() - t0)}
    summary["Z1"] = not summary["exceptional"]["Z1_failures"]
    summary["Z2"] = not summary["exceptional"]["Z2_failures"] and summary["exceptional"]["ring_sets"] == 482
    summary["Z3"]["held"] = not summary["Z3"]["disagree"]
    summary["Z4"] = not summary["classical"]["Z4_failures"] and not summary["classical"]["Z1_failures"] and \
        summary["classical"]["ring_sets"] == 3020
    summary["Z5"]["held"] = summary["Z5"]["worst_error"] is not None and summary["Z5"]["worst_error"] < 1e-9
    print(json.dumps({k: v for k, v in summary.items() if k != "type_A_sign_patterns"}, indent=1, default=str)[:4000])
    print("type A sign patterns:", len(summary["type_A_sign_patterns"]), summary["type_A_sign_patterns"][:40])
    if not only:
        OUT.write_text(json.dumps({"summary": summary, "ring_sets": results}, indent=1, default=str))


if __name__ == "__main__":
    main()
