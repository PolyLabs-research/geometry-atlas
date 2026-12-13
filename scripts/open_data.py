"""Why the open shapes hold: checks O1-O7 of docs/symmetry/open-predictions.md.

Weighted corner networks (one weight per kind of edge) on the open shapes of beyond-report (grand antiprism; generic orbit
polytopes of the rotation groups A4+, B4+, F4+) and on controls covered by the argument (three Wythoff shapes, the snub cube).
Uses the functions of scripts/beyond_data.py. Writes data/symmetry/open_*. Single process.
Run: OMP_NUM_THREADS=1 uv run python scripts/open_data.py
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from atlas.coxeter import gram  # noqa: E402
import beyond_data as b  # noqa: E402

OUT = ROOT / "data/symmetry"
SEED = 20261214
REL = 1e-7
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


class Shape:
    """Everything that does not depend on the weights."""

    def __init__(self, name, X, edges=None, mats=None, perms=None):
        self.name = name
        self.X = X - X.mean(axis=0)
        self.V, self.d = self.X.shape
        if mats is None:
            mats, perms = b.find_symmetries(self.X)
        self.mats, self.perms = mats, perms
        if edges is None:
            edges, _, _ = b.hull_edges(self.X, perms)
        self.E = np.sort(np.asarray(edges, dtype=np.int64), axis=1)
        self.ek = b.edge_kinds(self.E, perms)
        self.kinds = int(self.ek.max() + 1)
        self.Lk = [b.laplacian(self.V, self.E[self.ek == k]) for k in range(self.kinds)]
        fields, self.ck, reps, self.fixdims, self.consistency = b.sym_fields(mats, perms)
        B = np.stack([f.ravel() for f in fields], axis=1)
        self.Qo, _ = np.linalg.qr(B)
        self.Qk = []
        for L in self.Lk:
            LQ = np.stack([(L @ self.Qo[:, j].reshape(self.V, self.d)).ravel() for j in range(self.Qo.shape[1])], axis=1)
            Qm = self.Qo.T @ LQ
            self.Qk.append((Qm + Qm.T) / 2)

    def evaluate(self, w):
        L = sum(wk * Lk for wk, Lk in zip(w, self.Lk))
        ev, U = np.linalg.eigh(L)
        top = max(1.0, float(ev.max()))
        comps = int(np.sum(ev <= 1e-9 * top))
        lam = float(ev[comps])
        mult = int(np.sum(np.abs(ev - lam) <= REL * max(1.0, lam)))
        nxt = ev[ev > lam + REL * max(1.0, lam)]
        mu, Z = np.linalg.eigh(sum(wk * Qk for wk, Qk in zip(w, self.Qk)))
        R = (self.Qo @ Z[:, 0]).reshape(self.V, self.d)
        R /= np.linalg.norm(R, axis=1).max()
        return {"lambda_2": lam, "mult": mult, "components": comps, "mu_sym": float(mu[0]),
                "P": bool(comps == 1 and abs(mu[0] - lam) <= REL * max(1.0, lam)),
                "next": float(nxt[0]) if len(nxt) else None,
                "next_mult": int(np.sum(np.abs(ev - nxt[0]) <= REL * max(1.0, nxt[0]))) if len(nxt) else None,
                "low": U[:, comps:comps + mult], "R": R}

    def convex_copy(self, R):
        if np.linalg.matrix_rank(R, tol=1e-8) < self.d:
            return False
        Er, _, _ = b.hull_edges(R, self.perms)
        return bool(len(Er) == len(self.E) and np.array_equal(Er, self.E))


def dirichlet(rng, k, n):
    return rng.dirichlet(np.ones(k), size=n)


def near_plain(rng, k, n):
    return rng.uniform(0.8, 1.2, size=(n, k))


def wythoff_control(sid, shapes, groups, coords):
    s = shapes[sid]
    d = s["dim"]
    g, ring = s["constructions"][0].split(":")
    Mx = groups[g]["matrix"]
    Mx = np.array(json.loads(Mx) if isinstance(Mx, str) else Mx)
    N = np.linalg.cholesky(gram(Mx))
    X = np.array([row[:d] for row in coords[sid]], dtype=float)
    ringed = [i for i, ch in enumerate(ring) if ch == "1"]
    free = [i for i, ch in enumerate(ring) if ch == "0"]
    scale = float(np.linalg.norm(X, axis=1).max())
    dots = X @ N.T
    ok = np.all(dots[:, ringed] > 1e-8 * scale, axis=1)
    if free:
        ok &= np.all(np.abs(dots[:, free]) < 1e-8 * scale, axis=1)
    seed = int(np.flatnonzero(ok)[0])
    tree = cKDTree(X)
    a = float(tree.query(X, k=2)[0][:, 1].min())
    E = tree.query_pairs(a * (1 + 1e-6), output_type="ndarray")
    # the stored corners are centred; keep the frame so the mirror normals still apply
    sh = Shape(s["name"], X, edges=E)
    return sh, N[ringed], seed


def starve_read(sh, max_size=4):
    """Read, not predicted (added after the registered run): every minimal set of edge kinds whose removal disconnects the
    network; starve it (weight eps, others 1) and see whether P survives and whether the slowest pattern is constant on the
    clusters left behind."""
    out = []
    minimal = []
    for size in range(1, min(max_size, sh.kinds - 1) + 1):
        for S in itertools.combinations(range(sh.kinds), size):
            if any(set(m) <= set(S) for m in minimal):
                continue
            keep = sh.E[~np.isin(sh.ek, S)]
            A = sp.coo_matrix((np.ones(len(keep)), (keep[:, 0], keep[:, 1])), shape=(sh.V, sh.V))
            nc, lab = connected_components(A + A.T, directed=False)
            if nc == 1:
                continue
            minimal.append(S)
            C = np.zeros((sh.V, nc))
            C[np.arange(sh.V), lab] = 1
            C -= C.mean(axis=0)
            Qc, _ = np.linalg.qr(C)
            rec = {"kinds": list(S), "clusters": int(nc), "cluster_sizes": sorted(np.bincount(lab).tolist(), reverse=True)[:6], "eps": {}}
            for eps in (0.1, 0.01, 0.001):
                w = np.ones(sh.kinds)
                w[list(S)] = eps
                r = sh.evaluate(w)
                share = float(np.linalg.norm(Qc.T @ r["low"]) ** 2 / r["low"].shape[1])
                rec["eps"][str(eps)] = {"P": r["P"], "mult": r["mult"], "lambda_2": r["lambda_2"], "mu_sym": r["mu_sym"], "cluster_share": share}
            out.append(rec)
    return out


def main() -> None:
    rng = np.random.default_rng(SEED)
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    cols = ["shape"] + [f"x{k}" for k in range(1, 9)]
    vt = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = defaultdict(list)
    for i in range(len(vt["shape"])):
        coords[vt["shape"][i]].append([vt[f"x{k}"][i] for k in range(1, 9)])
    samples, checks_data = [], {}

    # ---------------- O1: Wythoff controls
    f_o1 = []
    for sid in ("3d-0014", "3d-0016", "4d-0012"):
        sh, Nr, seed = wythoff_control(sid, shapes, groups, coords)
        for w in dirichlet(rng, sh.kinds, 200):
            r = sh.evaluate(w)
            aw = Nr @ r["R"][seed]
            pos = bool(np.all(aw > 1e-9) or np.all(aw < -1e-9))
            samples.append({"shape": sh.name, "role": "control Wythoff", "w": json.dumps(w.tolist()), "P": r["P"],
                            "lambda_2": r["lambda_2"], "mult": r["mult"], "mu_sym": r["mu_sym"], "convex": None, "ring_positive": pos})
            if not (r["P"] and pos):
                f_o1.append([sh.name, w.tolist(), r["P"], pos])
        log(f"O1 control {sh.name}: kinds {sh.kinds}")

    # ---------------- O2: snub cube
    X = b.snub_cube()
    sh = Shape("snub cube", X)
    f_o2, o2_conv_noP, o2_P_nonconv = [], 0, 0
    for w in dirichlet(rng, sh.kinds, 200):
        r = sh.evaluate(w)
        conv = sh.convex_copy(r["R"])
        samples.append({"shape": sh.name, "role": "control u=1", "w": json.dumps(w.tolist()), "P": r["P"], "lambda_2": r["lambda_2"],
                        "mult": r["mult"], "mu_sym": r["mu_sym"], "convex": conv, "ring_positive": None})
        if conv and not r["P"]:
            f_o2.append([w.tolist(), r["lambda_2"], r["mu_sym"]])
        o2_P_nonconv += int(r["P"] and not conv)
    log(f"O2 snub cube done: convex-but-not-P {len(f_o2)}, P-but-not-convex {o2_P_nonconv}")

    # ---------------- grand antiprism
    ga = Shape("grand antiprism", b.grand_antiprism()[0])
    join = None
    for k in range(ga.kinds):
        rest = ga.E[ga.ek != k]
        A = sp.coo_matrix((np.ones(len(rest)), (rest[:, 0], rest[:, 1])), shape=(ga.V, ga.V))
        nc, lab = connected_components(A + A.T, directed=False)
        if nc == 2:
            join, ringlab = k, lab
    links = int(np.bincount(ga.E[ga.ek == join].ravel(), minlength=ga.V)[0])
    s = np.where(ringlab == 0, 1.0, -1.0)
    s /= np.linalg.norm(s)
    log(f"grand antiprism: kinds {ga.kinds}, joining kind {join} with {links} links per corner")

    # O4 on the fine grid
    grid_rows, f_o4 = [], []
    n = 60
    for i in range(1, n):
        for j in range(1, n - i):
            k3 = n - i - j
            w = np.array([i, j, k3], float) / n
            r = ga.evaluate(w)
            ring_val = float(s @ (sum(wk * Lk for wk, Lk in zip(w, ga.Lk)) @ s))
            overlap = float(np.linalg.norm(r["low"].T @ s))
            row = {"w0": w[0], "w1": w[1], "w2": w[2], "P": r["P"], "lambda_2": r["lambda_2"], "mult": r["mult"], "mu_sym": r["mu_sym"],
                   "ring_eigenvalue": ring_val, "ring_overlap": overlap, "next": r["next"], "convex": None}
            grid_rows.append(row)
            predicted_fail = ring_val < r["mu_sym"] * (1 - REL)
            if r["P"] == predicted_fail:
                f_o4.append(["boundary", w.tolist(), r["P"], ring_val, r["mu_sym"]])
            if not r["P"] and not (r["mult"] == 1 and overlap > 1 - 1e-6 and abs(r["lambda_2"] - ring_val) <= 1e-9 * max(1, ring_val)):
                f_o4.append(["pattern", w.tolist(), r["mult"], overlap, r["lambda_2"], ring_val])
    log(f"O4 grid: {len(grid_rows)} points, P holds at {sum(r['P'] for r in grid_rows)}")

    # O5 on the coarse grid
    f_o5_conv_noP, f_o5_P_nonconv = [], []
    n = 20
    coarse = []
    for i in range(1, n):
        for j in range(1, n - i):
            w = np.array([i, j, n - i - j], float) / n
            r = ga.evaluate(w)
            conv = ga.convex_copy(r["R"])
            coarse.append({"w0": w[0], "w1": w[1], "w2": w[2], "P": r["P"], "convex": conv})
            if conv and not r["P"]:
                f_o5_conv_noP.append(w.tolist())
            if r["P"] and not conv:
                f_o5_P_nonconv.append(w.tolist())
    o5_held = bool(f_o5_conv_noP) and not f_o5_P_nonconv
    log(f"O5 coarse: {len(coarse)} points; convex but not P {len(f_o5_conv_noP)}, P but not convex {len(f_o5_P_nonconv)}")

    # O3: the convex symmetric redrawings and their Izmestiev weights
    curve, f_o3 = [], []
    F1 = ga.Qo[:, 0].reshape(ga.V, ga.d)
    F2 = ga.Qo[:, 1].reshape(ga.V, ga.d)
    for t in np.linspace(0, np.pi, 360, endpoint=False):
        D = np.cos(t) * F1 + np.sin(t) * F2
        D /= np.linalg.norm(D, axis=1).max()
        conv = ga.convex_copy(D)
        rec = {"theta": float(t), "convex": conv, "w0": None, "w1": None, "w2": None, "P": None, "same_drawing": None, "within_kind_spread": None}
        if conv:
            z = b.izmestiev(D, ga.E)
            wk = np.array([z["w"][ga.ek == k].mean() for k in range(ga.kinds)])
            spread = max(float(np.ptp(z["w"][ga.ek == k]) / wk[k]) for k in range(ga.kinds))
            wk = wk / wk.sum()
            r = ga.evaluate(wk)
            cosang = abs(float(r["R"].ravel() @ D.ravel()) / (np.linalg.norm(r["R"]) * np.linalg.norm(D)))
            rec.update({"w0": wk[0], "w1": wk[1], "w2": wk[2], "P": r["P"], "same_drawing": bool(cosang > 1 - 1e-9), "within_kind_spread": spread})
            if not (r["P"] and cosang > 1 - 1e-9 and spread < 1e-9):
                f_o3.append([float(t), wk.tolist(), r["P"], cosang, spread])
        curve.append(rec)
    log(f"O3 curve: {sum(c['convex'] for c in curve)} of 360 symmetric drawings are convex copies")

    # threshold on the joining edges, inner kinds at weight 1
    def fails(tj):
        w = np.ones(ga.kinds)
        w[join] = tj
        return not ga.evaluate(w)["P"]
    lo, hi = 1e-4, 1.0
    if fails(hi) or not fails(lo):
        threshold = None
    else:
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if fails(mid) else (lo, mid)
        threshold = hi
    plain_ga = ga.evaluate(np.ones(ga.kinds))
    log(f"grand antiprism threshold on joining edges: {threshold}")

    # ---------------- 4D orbits: O6, O7
    f_o6, f_o7, orbit_read, orbit_shapes = [], [], {}, []
    expected_edges = {"A4": 270, "B4": 864, "F4": 2592}
    for gname in ("A4", "B4", "F4"):
        Mx = groups[gname]["matrix"]
        Mx = np.array(json.loads(Mx) if isinstance(Mx, str) else Mx)
        W = b.coxeter_elements(np.linalg.cholesky(gram(Mx)))
        Wp = W[np.linalg.det(W) > 0]
        x = rng.standard_normal(4)
        x /= np.linalg.norm(x)
        sh = Shape(f"{gname}+ orbit", Wp @ x)
        orbit_shapes.append(sh)
        if len(sh.E) != expected_edges[gname]:
            f_o6.append([sh.name, "network differs", len(sh.E)])
        fail_kinds, fail_mults, fails_n = Counter(), Counter(), 0
        conv_noP = P_nonconv = 0
        for tag, ws in (("random", dirichlet(rng, sh.kinds, 300)), ("near plain", near_plain(rng, sh.kinds, 100))):
            for w in ws:
                r = sh.evaluate(w)
                conv = sh.convex_copy(r["R"]) if gname == "A4" else None
                samples.append({"shape": sh.name, "role": f"open {tag}", "w": json.dumps(w.tolist()), "P": r["P"], "lambda_2": r["lambda_2"],
                                "mult": r["mult"], "mu_sym": r["mu_sym"], "convex": conv, "ring_positive": None})
                if conv is not None:
                    conv_noP += int(conv and not r["P"])
                    P_nonconv += int(r["P"] and not conv)
                if not r["P"]:
                    fails_n += 1
                    fail_mults[r["mult"]] += 1
                    fail_kinds[int(np.argmin(w))] += 1
                    if r["mult"] >= 4:
                        f_o6.append([sh.name, tag, w.tolist(), r["mult"]])
                    if tag == "near plain":
                        f_o7.append([sh.name, w.tolist(), r["lambda_2"], r["mu_sym"]])
        plain = sh.evaluate(np.ones(sh.kinds))
        kind_sizes = [int(np.sum(sh.ek == k)) for k in range(sh.kinds)]
        orbit_read[sh.name] = {"corners": sh.V, "edges": int(len(sh.E)), "kinds": sh.kinds, "kind_sizes": kind_sizes,
                               "fails": fails_n, "fail_multiplicities": dict(fail_mults), "starved_kind_in_fails": dict(fail_kinds),
                               "convex_not_P": conv_noP if gname == "A4" else None, "P_not_convex": P_nonconv if gname == "A4" else None,
                               "plain_lambda_2": plain["lambda_2"], "plain_next": plain["next"], "plain_next_mult": plain["next_mult"],
                               "plain_P": plain["P"]}
        log(f"{sh.name}: kinds {sh.kinds} sizes {kind_sizes}; fails {fails_n} of 400, mults {dict(fail_mults)}")

    # O7 for the grand antiprism too
    for w in near_plain(rng, ga.kinds, 100):
        r = ga.evaluate(w)
        samples.append({"shape": ga.name, "role": "open near plain", "w": json.dumps(w.tolist()), "P": r["P"], "lambda_2": r["lambda_2"],
                        "mult": r["mult"], "mu_sym": r["mu_sym"], "convex": None, "ring_positive": None})
        if not r["P"]:
            f_o7.append([ga.name, w.tolist(), r["lambda_2"], r["mu_sym"]])

    grid_share = sum(r["P"] for r in grid_rows) / len(grid_rows)
    chk = lambda cid, st, nn, f, held=None: {"check": cid, "statement": st, "cases_checked": nn,
                                             "held": (bool(nn) and not f) if held is None else held, "failure_count": len(f), "failures": f[:12]}
    checks = [
        chk("O1", "Wythoff controls: P_w at every weighting, ring weights positive", 600, f_o1),
        chk("O2", "snub cube: convex copy implies P_w", 200, f_o2),
        chk("O3", "grand antiprism: at Izmestiev weights of convex redrawings, P and the same drawing", sum(c["convex"] for c in curve), f_o3),
        chk("O4", "grand antiprism: failures are exactly the ring-against-ring pattern undercutting", len(grid_rows), f_o4),
        chk("O5", "grand antiprism: convex region strictly contains the P region", len(coarse), f_o5_P_nonconv,
            held=o5_held),
        chk("O6", "4D orbits: failing patterns have multiplicity below 4", 1200, f_o6),
        chk("O7", "all four open shapes: P within 20% of plain weights", 400, f_o7),
    ]
    starvation = {sh.name: starve_read(sh) for sh in [ga] + orbit_shapes}
    log("starvation read done")
    read = {"starvation_unregistered": starvation, "grid_share_P": grid_share, "threshold_join_weight": threshold, "join_links_per_corner": links,
            "o5_convex_not_P": len(f_o5_conv_noP), "o5_P_not_convex": len(f_o5_P_nonconv),
            "o2_P_not_convex": o2_P_nonconv, "orbits": orbit_read,
            "grand_antiprism_plain": {"lambda_2": plain_ga["lambda_2"], "next": plain_ga["next"], "next_mult": plain_ga["next_mult"],
                                      "ring_eigenvalue": float(s @ (sum(ga.Lk) @ s))},
            "curve_convex_count": sum(c["convex"] for c in curve)}
    pq.write_table(pa.Table.from_pylist(grid_rows), OUT / "open_grid.parquet")
    pq.write_table(pa.Table.from_pylist(coarse), OUT / "open_coarse.parquet")
    pq.write_table(pa.Table.from_pylist(curve), OUT / "open_curve.parquet")
    pq.write_table(pa.Table.from_pylist(samples), OUT / "open_samples.parquet")
    (OUT / "open_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": read}, indent=1, default=float))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failure_count"], c["failures"][:3])
    print(json.dumps(read, indent=1, default=float))
    log("done")


if __name__ == "__main__":
    main()
