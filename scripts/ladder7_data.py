"""The ladder, stage 7: checks V0-V6 of docs/symmetry/ladder7-predictions.md and the read-only items.

For each of the 373 catalogue shapes (uniform, unit weights):
- the vertex figure at every corner, its moments mu_m (m = 1..14) and its design strength t_v;
- the mean law F_k = delta (1 - P_k(alpha)) and the spread law V_k = delta^2 sum_m a_{k,m}(alpha) mu_m (Gegenbauer's addition
  formula), against the graph-side moments (k <= 8) and, for shapes with at most 1,000 corners, the degree-k spectral measure
  itself;
- exactness of zonal harmonics of degree k <= 8 at five random centres;
- the stabilizer W_J x| H_R: |R|, the components of J, transitivity, the type and d2 of W_J when J is connected;
- for stage 1's complete ladders (and, read, the other one-orbit shapes with at most 2,000 corners): the orbital algebra of
  W x| H_R on the corners and whether it commutes.
Then the verdicts, with stage 1's spectra and stage 6's representations.
Writes data/symmetry/ladder7_shapes.parquet, ladder7_pairs.parquet and ladder7_checks.json. Single process.
Run: OMP_NUM_THREADS=2 uv run python scripts/ladder7_data.py
     OMP_NUM_THREADS=2 uv run python scripts/ladder7_data.py --only 3d-0003 4d-0044 --no-write
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.linalg as sl
from scipy.spatial import cKDTree
from scipy.special import eval_chebyt, eval_gegenbauer
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder_data import CAP, edges_of, load  # noqa: E402  (stage 1's shapes and edges)
from ladder_predict import automorphisms  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
KMAX = 14            # moments and laws computed up to this degree (registered)
KCHECK = 8           # graph-side, spectral and exactness checks up to this degree (registered)
SPECTRAL_MAX = 1000  # eigendecomposition for shapes with at most this many corners (registered)
ORBITAL_MAX = 2000   # orbital algebra read for one-orbit shapes with at most this many corners
DESIGN_TOL = 1e-12   # mu_m below this counts as zero (registered)
EXACT_TOL = 1e-9     # zonal residual below this counts as exact (registered)
CENTRES = 5


def geg(k: int, D: int, t) -> np.ndarray:
    """Gegenbauer polynomial of degree k for the unit sphere in R^D, normalized to 1 at t = 1 (Chebyshev T_k when D = 2)."""
    t = np.asarray(t, dtype=float)
    if k == 0:
        return np.ones_like(t)
    if D == 2:
        return eval_chebyt(k, t)
    lam = (D - 2) / 2
    return eval_gegenbauer(k, lam, t) / eval_gegenbauer(k, lam, 1.0)


def addition(k: int, d: int, alpha: float) -> np.ndarray:
    """a_{k,m}(alpha), m = 0..k: P_k^{(d)}(alpha^2 + beta^2 t) = sum_m a_{k,m} P_m^{(d-1)}(t), solved at k+1 Chebyshev nodes."""
    beta2 = 1.0 - alpha * alpha
    nodes = np.cos(np.pi * (np.arange(k + 1) + 0.5) / (k + 1))
    B = np.stack([geg(m, d - 1, nodes) for m in range(k + 1)], axis=1)
    return np.linalg.solve(B, geg(k, d, alpha * alpha + beta2 * nodes))


# ---------- the group side: diagram, stabilizer, orbit in the group's own frame ----------

def diagram(gm: dict, group: str) -> tuple[int, list]:
    row = gm[group]
    edges = json.loads(row["edges"]) if isinstance(row["edges"], str) else row["edges"]
    return int(row["rank"]), [tuple(int(v) for v in e) for e in edges]


def components(nodes: set[int], edges: list) -> list[frozenset]:
    """Connected components of the subdiagram on `nodes` (1-based labels)."""
    adj = defaultdict(set)
    for a, b, _ in edges:
        if a in nodes and b in nodes:
            adj[a].add(b)
            adj[b].add(a)
    seen, out = set(), []
    for v in sorted(nodes):
        if v in seen:
            continue
        comp, stack = {v}, [v]
        while stack:
            u = stack.pop()
            for w in adj[u]:
                if w not in comp:
                    comp.add(w)
                    stack.append(w)
        seen |= comp
        out.append(frozenset(comp))
    return out


def subtype(comp: frozenset, edges: list) -> tuple[str, int]:
    """Type of a connected subdiagram of a finite Coxeter diagram, and d2 (the second-smallest degree of its group)."""
    r = len(comp)
    sub = [(a, b, lab) for a, b, lab in edges if a in comp and b in comp]
    if r == 1:
        return "A1", 0
    deg = defaultdict(int)
    for a, b, _ in sub:
        deg[a] += 1
        deg[b] += 1
    labels = sorted(lab for _, _, lab in sub)
    if max(deg.values()) == 3:                       # branched: D or E
        centre = next(v for v in comp if deg[v] == 3)
        adj = defaultdict(set)
        for a, b, _ in sub:
            adj[a].add(b)
            adj[b].add(a)
        arms = []
        for start in adj[centre]:
            length, prev, cur = 1, centre, start
            while True:
                nxt = [w for w in adj[cur] if w != prev]
                if not nxt:
                    break
                prev, cur, length = cur, nxt[0], length + 1
            arms.append(length)
        arms.sort()
        if arms[0] == 1 and arms[1] == 1:
            return f"D{r}", 4
        return {(1, 2, 2): ("E6", 5), (1, 2, 3): ("E7", 6), (1, 2, 4): ("E8", 8)}[tuple(arms)]
    if r == 2:
        p = labels[0]
        return ("A2", 3) if p == 3 else (f"I2({p})", p)
    if all(lab == 3 for lab in labels):
        return f"A{r}", 3
    big = [lab for lab in labels if lab > 3]
    assert len(big) == 1, (comp, sub)
    lab = big[0]
    end_nodes = {v for v in comp if deg[v] == 1}
    at_end = any(l == lab and (a in end_nodes or b in end_nodes) for a, b, l in sub)
    if lab == 4:
        return (f"B{r}", 4) if at_end else ("F4", 6)
    if lab == 5:
        return {3: ("H3", 6), 4: ("H4", 12)}[r]
    raise ValueError((comp, sub))


def stabilizer(construction: str, gm: dict) -> dict:
    group, ring = construction.split(":")
    rank, edges = diagram(gm, group)
    R = {i + 1 for i, ch in enumerate(ring) if ch == "1"}
    J = set(range(1, rank + 1)) - R
    aut = automorphisms(rank, edges)
    aut_r = [p for p in aut if {p[i - 1] for i in R} == R]
    comps = components(J, edges)
    # transitivity of H_R on the components of J
    if comps:
        reach = {comps[0]}
        changed = True
        while changed:
            changed = False
            for p in aut_r:
                for c in list(reach):
                    img = frozenset(p[i - 1] for i in c)
                    if img not in reach:
                        reach.add(img)
                        changed = True
        transitive = len(reach) == len(comps)
    else:
        transitive = True
    jtype, d2 = (subtype(comps[0], edges) if len(comps) == 1 else (None, None))
    return {"group": group, "rank": rank, "edges": edges, "R": sorted(R), "J": sorted(J), "aut_r": aut_r,
            "rings": len(R), "j_components": len(comps), "j_sizes": sorted(len(c) for c in comps),
            "hr_order": len(aut_r), "transitive": transitive, "irreducible": len(R) == 1 and transitive,
            "j_type": jtype, "j_d2": d2}


def frame(rank: int, edges: list) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    M = np.full((rank, rank), 2.0)
    for a, b, lab in edges:
        M[a - 1, b - 1] = M[b - 1, a - 1] = lab
    C = -np.cos(np.pi / M)
    np.fill_diagonal(C, 1.0)
    N = np.linalg.cholesky(C)                       # rows: unit simple normals
    Wt = np.linalg.inv(N.T)                         # rows: fundamental weights
    gens = [np.eye(rank) - 2 * np.outer(n, n) for n in N]
    return N, Wt, gens


def orbital_algebra(st: dict, rng: np.random.Generator) -> dict:
    """Orbits of W_J x| H_R on the corners and commutativity of the orbital algebra of W x| H_R."""
    N, Wt, gens = frame(st["rank"], st["edges"])
    x0 = sum(Wt[i - 1] for i in st["R"])
    key = lambda v: tuple(np.round(v, 7))          # noqa: E731
    pts, index = [x0], {key(x0): 0}
    parent, via = [-1], [-1]
    i = 0
    while i < len(pts):
        for gi, g in enumerate(gens):
            y = g @ pts[i]
            k = key(y)
            if k not in index:
                index[k] = len(pts)
                pts.append(y)
                parent.append(i)
                via.append(gi)
        i += 1
    P = np.array(pts)
    n = len(P)
    tree = cKDTree(P)

    def perm(T: np.ndarray) -> np.ndarray:
        dist, idx = tree.query(P @ T.T)
        assert dist.max() < 1e-6
        return idx

    gperm = [perm(g) for g in gens]
    hperm = []
    for p in st["aut_r"]:
        Ns = N[[p[i] - 1 for i in range(st["rank"])]]          # row i: n_{sigma(i)}
        T = Ns.T @ np.linalg.inv(N.T)
        assert np.allclose(T @ T.T, np.eye(st["rank"]), atol=1e-9)
        hperm.append(perm(T))
    # orbits of the stabilizer S = W_J x| H_R
    lab = np.arange(n)

    def find(a: int) -> int:
        while lab[a] != a:
            lab[a] = lab[lab[a]]
            a = lab[a]
        return a

    for pm in [gperm[j - 1] for j in st["J"]] + hperm:
        for a in range(n):
            ra, rb = find(a), find(int(pm[a]))
            if ra != rb:
                lab[ra] = rb
    roots = np.array([find(a) for a in range(n)])
    _, orbit = np.unique(roots, return_inverse=True)
    r = int(orbit.max()) + 1
    out = {"corners_rebuilt": n, "stab_orbits": r}
    if n > ORBITAL_MAX:
        return out
    # g_x^{-1} as a permutation for every corner, along the BFS tree
    inv = np.empty((n, n), dtype=np.int64)
    inv[0] = np.arange(n)
    for c in range(1, n):
        inv[c] = inv[parent[c]][gperm[via[c]]]
    Lab = orbit[inv]                                   # Lab[x, y] = orbit of g_x^{-1} y
    assert (Lab[np.arange(n), np.arange(n)] == orbit[0]).all()
    c1, c2 = rng.normal(size=r), rng.normal(size=r)
    C1, C2 = c1[Lab], c2[Lab]
    comm = np.linalg.norm(C1 @ C2 - C2 @ C1) / (np.linalg.norm(C1) * np.linalg.norm(C2))
    out["commutator"] = float(comm)
    return out


# ---------- the shape side ----------

def analyse(s: dict, st: dict, rng: np.random.Generator) -> dict:
    t0 = time.time()
    X = s["X"] - s["X"].mean(axis=0)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    n, d = X.shape
    E = edges_of(X)
    deg = np.bincount(E.ravel(), minlength=n)
    assert deg.min() == deg.max(), "not regular"
    delta = int(deg[0])
    nbr = [[] for _ in range(n)]
    for a, b in E:
        nbr[a].append(b)
        nbr[b].append(a)
    NB = np.array(nbr)                                  # n x delta
    ip = (X[E[:, 0]] * X[E[:, 1]]).sum(axis=1)
    alpha = float(ip.mean())
    beta = float(np.sqrt(1 - alpha * alpha))
    Y = X[NB]                                           # n x delta x d
    Z = (Y - alpha * X[:, None, :]) / beta
    znorm_err = float(np.abs(np.linalg.norm(Z, axis=2) - 1).max())
    Gz = Z @ Z.transpose(0, 2, 1)
    mu_all = np.stack([geg(m, d - 1, Gz).mean(axis=(1, 2)) for m in range(1, KMAX + 1)], axis=1)   # n x KMAX
    mu = mu_all[0]
    mu_spread = float((mu_all.max(axis=0) - mu_all.min(axis=0)).max())
    tv = 0
    while tv < KMAX and abs(mu[tv]) < DESIGN_TOL:
        tv += 1
    F, V, amin, a0err = [0.0], [0.0], 0.0, 0.0
    for k in range(1, KMAX + 1):
        a = addition(k, d, alpha)
        amin = min(amin, float(a.min()))
        a0err = max(a0err, abs(a[0] - geg(k, d, alpha) ** 2))
        F.append(delta * (1 - float(geg(k, d, alpha))))
        V.append(delta * delta * float((a[1:] * mu[:k]).sum()))
    sigma = [float(np.sqrt(max(v, 0.0))) for v in V]
    # graph side, k <= KCHECK
    Gy = Y @ Y.transpose(0, 2, 1)
    first, second, var_graph, resid = [], [], [], []
    U = rng.normal(size=(CENTRES, d))
    U /= np.linalg.norm(U, axis=1, keepdims=True)
    for k in range(1, KCHECK + 1):
        m1 = float(geg(k, d, ip).sum() * 2 / n)
        m2 = float(geg(k, d, Gy).sum(axis=(1, 2)).mean())
        first.append(m1)
        second.append(m2)
        var_graph.append(m2 - m1 * m1)
        f = geg(k, d, X @ U.T)                                    # n x CENTRES
        Af = f[NB].sum(axis=1)
        r = np.linalg.norm(Af - delta * geg(k, d, alpha) * f, axis=0) / (delta * np.linalg.norm(f, axis=0))
        resid.append(float(r.max()))
    row = {"shape": s["shape"], "construction": st["construction"], "dim": d, "corners": n, "delta": delta,
           "alpha": alpha, "alpha_spread": float(ip.max() - ip.min()), "znorm_err": znorm_err,
           "mu": [float(x) for x in mu], "mu_spread": mu_spread, "t_v": tv,
           "F": F, "V": V, "sigma": sigma, "a_min": amin, "a0_err": float(a0err),
           "graph_first": first, "graph_second": second, "graph_var": var_graph, "resid": resid,
           **{k: st[k] for k in ("rings", "j_components", "j_sizes", "hr_order", "transitive", "irreducible", "j_type", "j_d2")}}
    # spectral measure, small shapes
    if n <= SPECTRAL_MAX:
        A = np.zeros((n, n))
        A[E[:, 0], E[:, 1]] = 1
        A[E[:, 1], E[:, 0]] = 1
        vals, vecs = sl.eigh(A)
        G = X @ X.T
        wmin, wsum, smean, svar = [], [], [], []
        for k in range(1, KCHECK + 1):
            Mk = geg(k, d, G)
            w = (vecs * (Mk @ vecs)).sum(axis=0) / n
            wmin.append(float(w.min()))
            wsum.append(float(w.sum()))
            m1 = float((vals * w).sum())
            smean.append(m1)
            svar.append(float((vals * vals * w).sum() - m1 * m1))
        row.update({"spec_wmin": wmin, "spec_wsum": wsum, "spec_mean": smean, "spec_var": svar})
    row["seconds"] = round(time.time() - t0, 2)
    return row


# ---------- verdicts ----------

def judge(rows: list[dict], s1: dict, eig1: dict, reps6: dict, tau6: dict) -> tuple[dict, list[dict]]:
    by = {r["shape"]: r for r in rows}
    out = {}
    # V0: lambda_2 <= F_1, equality exactly in the one-orbit shapes
    over, eq_set, one = [], set(), set()
    for sid, r in by.items():
        lam2 = eig1[sid][1]["frequency"]
        F1 = r["F"][1]
        if lam2 > F1 * (1 + 1e-9):
            over.append(sid)
        if abs(lam2 - F1) <= 1e-8 * F1:
            eq_set.add(sid)
        if s1[sid]["r_prime"] == 1:
            one.add(sid)
    out["V0"] = {"held": not over and eq_set == one, "shapes": len(by), "exceeding": over, "equal": len(eq_set),
                 "one_orbit": len(one), "equal_not_one_orbit": sorted(eq_set - one), "one_orbit_not_equal": sorted(one - eq_set)}
    # V1: spectral measure, small shapes
    bad1, worst_mean = [], 0.0
    for sid, r in by.items():
        if "spec_mean" not in r:
            continue
        for k in range(1, KCHECK + 1):
            target = r["delta"] * (1 - r["F"][k] / r["delta"]) if r["delta"] else 0.0   # delta P_k(alpha)
            err = abs(r["spec_mean"][k - 1] - target) / r["delta"]
            worst_mean = max(worst_mean, err)
            if r["spec_wmin"][k - 1] < -1e-10 or abs(r["spec_wsum"][k - 1] - 1) > 1e-9 or err > 1e-9:
                bad1.append((sid, k))
    out["V1"] = {"held": not bad1, "shapes": sum("spec_mean" in r for r in by.values()), "failures": bad1[:20],
                 "worst_relative_mean_error": worst_mean}
    # V2: spread law
    bad2, worst_g, worst_s = [], 0.0, 0.0
    for sid, r in by.items():
        d2 = r["delta"] ** 2
        for k in range(1, KCHECK + 1):
            eg = abs(r["graph_var"][k - 1] - r["V"][k]) / d2
            worst_g = max(worst_g, eg)
            es = abs(r["spec_var"][k - 1] - r["V"][k]) / d2 if "spec_var" in r else 0.0
            worst_s = max(worst_s, es)
            if eg > 1e-8 or es > 1e-8:
                bad2.append((sid, k))
        if r["a_min"] < -1e-10 or min(r["mu"]) < -1e-12:
            bad2.append((sid, "sign"))
    out["V2"] = {"held": not bad2, "failures": bad2[:20], "worst_graph": worst_g, "worst_spectral": worst_s,
                 "worst_a_min": min(r["a_min"] for r in by.values()), "worst_mu_min": min(min(r["mu"]) for r in by.values()),
                 "worst_a0_error": max(r["a0_err"] for r in by.values())}
    # V3a: exact iff design
    mism, exact_count = [], 0
    for sid, r in by.items():
        for k in range(1, KCHECK + 1):
            exact = r["resid"][k - 1] < EXACT_TOL
            exact_count += exact
            if exact != (r["t_v"] >= k):
                mism.append((sid, k, r["resid"][k - 1], r["t_v"]))
    # V3b: stage 1's eigenspaces at F_k hold all of layer k
    bad3b, tested3b = [], 0
    for sid, r in by.items():
        top = min(r["t_v"], KCHECK, CAP[r["dim"]], len(s1[sid]["layer_dims"]) - 1)
        for k in range(1, top + 1):
            tested3b += 1
            tol = 1e-6 * max(1.0, r["delta"])
            got = sum(e["multiplicity"] * e["profile"][k] for e in eig1[sid].values()
                      if abs(e["frequency"] - r["F"][k]) <= tol and k < len(e["profile"]))
            want = s1[sid]["layer_dims"][k]
            if abs(got - want) > 1e-6:
                bad3b.append((sid, k, got, want))
    out["V3"] = {"held": not mism and not bad3b, "a_mismatches": mism[:20], "a_mismatch_count": len(mism),
                 "exact_pairs": exact_count, "b_tested": tested3b, "b_failures": bad3b[:20]}
    # V4: design strength
    t0_set = {sid for sid, r in by.items() if r["t_v"] == 0}
    multi = {sid for sid in by if s1[sid]["r_prime"] > 1}
    b_bad = [sid for sid in one if (by[sid]["t_v"] >= 2) != by[sid]["irreducible"]]
    c_scope = [sid for sid, r in by.items() if r["rings"] == 1 and r["j_components"] == 1]
    c_bad = [sid for sid in c_scope if by[sid]["t_v"] < by[sid]["j_d2"] - 1]
    out["V4"] = {"held": t0_set == multi and len(multi) == 281 and not b_bad and not c_bad,
                 "a": {"t_v_zero": len(t0_set), "multi_orbit": len(multi), "differ": sorted(t0_set ^ multi)},
                 "b": {"one_orbit": len(one), "irreducible": sum(by[s]["irreducible"] for s in one),
                       "t_v_at_least_2": sum(by[s]["t_v"] >= 2 for s in one), "failures": b_bad},
                 "c": {"scope": len(c_scope), "failures": c_bad}}
    # V5: complete ladders are Gelfand pairs
    complete = [sid for sid in by if s1[sid]["complete_ladder"]]
    v5_bad = [sid for sid in complete if by[sid].get("commutator") is None or by[sid]["commutator"] > 1e-10]
    out["V5"] = {"held": len(complete) == 46 and not v5_bad, "complete": len(complete), "failures": v5_bad,
                 "worst_commutator": max((by[s].get("commutator") or 0.0) for s in complete) if complete else None}
    # V6: bands and inversions
    pairs = []
    for sid, reps in reps6.items():
        r = by[sid]
        for i, (b, lam, name) in enumerate(reps):
            for b2, lam2, name2 in reps[i + 1:]:
                lo, hi = ((b, lam, name), (b2, lam2, name2)) if b < b2 else ((b2, lam2, name2), (b, lam, name))
                if lo[0] == hi[0] or hi[0] > KMAX:
                    continue
                sep = r["F"][hi[0]] - 2 * r["sigma"][hi[0]] > r["F"][lo[0]] + 2 * r["sigma"][lo[0]]
                inv = lo[1] - hi[1] > 1e-9 * max(1.0, abs(hi[1]))
                pairs.append({"shape": sid, "b": lo[0], "b2": hi[0], "lam": lo[1], "lam2": hi[1], "separated": bool(sep),
                              "inverted": bool(inv)})
    nsep = sum(p["separated"] for p in pairs)
    ninv = sum(p["inverted"] for p in pairs)
    sep_inv = sum(p["separated"] and p["inverted"] for p in pairs)
    a6 = sep_inv / nsep if nsep else 0.0
    b6 = (ninv - sep_inv) / ninv if ninv else 1.0
    out["V6"] = {"held": a6 <= 0.01 and b6 >= 0.90, "pairs": len(pairs), "separated": nsep, "inverted": ninv,
                 "separated_and_inverted": sep_inv, "a_share": a6, "b_share": b6,
                 "examples": [p for p in pairs if p["separated"] and p["inverted"]][:10]}
    # read: separation per shape vs tau
    seps, taus = [], []
    for sid in reps6:
        r = by[sid]
        top = max(b for b, _, _ in reps6[sid] if b <= KMAX)
        ratios = [(r["F"][k + 1] - r["F"][k]) / (r["sigma"][k] + r["sigma"][k + 1])
                  if (r["sigma"][k] + r["sigma"][k + 1]) > 0 else np.inf for k in range(0, top)]
        if ratios and tau6.get(sid) is not None:
            seps.append(min(ratios))
            taus.append(tau6[sid])
    finite = [(a, b) for a, b in zip(seps, taus) if np.isfinite(a)]
    rho = spearmanr([a for a, _ in finite], [b for _, b in finite]).statistic if len(finite) > 2 else None
    out["read"] = {"separation_vs_tau_spearman": None if rho is None else float(rho), "shapes": len(seps),
                   "infinite_separation": sum(1 for a in seps if not np.isfinite(a)),
                   "tau1_share_sep_ge_1": float(np.mean([t >= 1 - 1e-12 for a, t in zip(seps, taus) if a >= 1])) if any(a >= 1 for a in seps) else None,
                   "tau1_share_sep_lt_1": float(np.mean([t >= 1 - 1e-12 for a, t in zip(seps, taus) if a < 1])) if any(a < 1 for a in seps) else None,
                   "monotone_F_upto_top": sum(all(r["F"][k + 1] > r["F"][k] for k in range(min(KMAX, len(s1[r["shape"]]["layer_dims"]) - 1)))
                                              for r in by.values()),
                   "t_v_histogram": {str(t): sum(r["t_v"] == t for r in by.values()) for t in range(0, KMAX + 1)}}
    return out, pairs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--no-write", action="store_true")
    args = ap.parse_args()
    shapes, _ = load()
    s1 = {r["shape"]: r for r in pq.read_table(OUT / "ladder_shapes.parquet").to_pylist()}
    eig1 = defaultdict(dict)
    for e in pq.read_table(OUT / "ladder_eigenspaces.parquet",
                           columns=["shape", "rung", "frequency", "multiplicity", "profile"]).to_pylist():
        eig1[e["shape"]][e["rung"]] = e
    gm = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    reps6 = defaultdict(list)
    for r in pq.read_table(OUT / "ladder6_reps.parquet").to_pylist():
        if r["lowest_copy_layer"] is not None and r["lambda_min"] is not None:
            reps6[r["shape"]].append((int(r["lowest_copy_layer"]), float(r["lambda_min"]), r.get("dim")))
    tau6 = {r["shape"]: r["tau_lowest_layer"] for r in pq.read_table(OUT / "ladder6_shapes.parquet").to_pylist()}
    rng = np.random.default_rng(7)
    rows = []
    t_start = time.time()
    for s in shapes:
        if args.only and s["shape"] not in args.only:
            continue
        construction = s1[s["shape"]]["construction"]
        st = stabilizer(construction, gm)
        st["construction"] = construction
        row = analyse(s, st, rng)
        if s1[s["shape"]]["complete_ladder"] or (s1[s["shape"]]["r_prime"] == 1 and row["corners"] <= ORBITAL_MAX):
            row.update(orbital_algebra(st, rng))
        rows.append(row)
        print(f"{s['shape']:9s} {construction:14s} n={row['corners']:5d} delta={row['delta']:3d} t_v={row['t_v']:2d} "
              f"resid1={row['resid'][0]:.1e} comm={row.get('commutator', float('nan')):.1e} {row['seconds']:.1f}s "
              f"[{time.time() - t_start:.0f}s]", flush=True)
    if args.only:
        return
    checks, pairs = judge(rows, s1, eig1, {k: v for k, v in reps6.items() if k in {r['shape'] for r in rows}}, tau6)
    checks["seconds"] = round(time.time() - t_start, 1)
    for key in ("V0", "V1", "V2", "V3", "V4", "V5", "V6"):
        print(key, "HELD" if checks[key]["held"] else "FAILED", json.dumps({k: v for k, v in checks[key].items() if k != "held"}, default=str)[:600])
    print("read", json.dumps(checks["read"], default=str))
    if not args.no_write:
        for r in rows:
            for key in ("spec_wmin", "spec_wsum", "spec_mean", "spec_var", "commutator", "corners_rebuilt", "stab_orbits"):
                r.setdefault(key, None)
        pq.write_table(pa.Table.from_pylist(rows), OUT / "ladder7_shapes.parquet")
        pq.write_table(pa.Table.from_pylist(pairs), OUT / "ladder7_pairs.parquet")
        (OUT / "ladder7_checks.json").write_text(json.dumps(checks, indent=1, default=str))


if __name__ == "__main__":
    main()
