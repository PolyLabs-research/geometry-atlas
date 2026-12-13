"""Why the slowest symmetric drawing stays convex without mirrors: checks K1-K6 of docs/symmetry/convexity-predictions.md.

K1 the regression lemma on every finite irreducible Coxeter group of rank 3-8; K2 the omnisnub consequence (linear algebra);
K3 chamber versus network on omnisnub orbits (exact hulls); K4 the arc rule on 2-dimensional field spaces; K5 the acute-edge rule
on Catalan solids; K6 random T_h orbits. Uses scripts/beyond_data.py and scripts/open_data.py. Writes data/symmetry/convexity_*.
Single process. Run: OMP_NUM_THREADS=1 uv run python scripts/convexity_data.py
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from atlas.coxeter import gram  # noqa: E402
import beyond_data as b  # noqa: E402
import open_data as o  # noqa: E402

OUT = ROOT / "data/symmetry"
SEED = 20261215
T0 = time.time()
GROUPS = ["A3", "A4", "A5", "A6", "A7", "A8", "B3", "B4", "B5", "B6", "B7", "B8", "D4", "D5", "D6", "D7", "D8", "E6", "E7", "E8",
          "F4", "H3", "H4"]


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


def coxeter(name, groups):
    Mx = groups[name]["matrix"]
    Mx = np.array(json.loads(Mx) if isinstance(Mx, str) else Mx)
    C = gram(Mx)
    N = np.linalg.cholesky(C)                 # rows: unit normals of the fundamental chamber
    Om = np.linalg.inv(N).T                   # rows: fundamental weights, <omega_i, n_j> = delta_ij
    return Mx, C, N, Om


def lemma_coefficients(Wg):
    """Coefficients of the projection of omega_i onto span{omega_k: k in K}, for every K and i outside it."""
    n = len(Wg)
    worst, zeros, total = np.inf, 0, 0
    for r in range(1, n):
        for K in itertools.combinations(range(n), r):
            K = list(K)
            WKK = Wg[np.ix_(K, K)]
            for i in range(n):
                if i in K:
                    continue
                a = np.linalg.solve(WKK, Wg[K, i])
                worst = min(worst, float(a.min()))
                zeros += int(np.sum(np.abs(a) < 1e-12))
                total += len(a)
    return worst, zeros, total


def face_projectors(Om):
    n = len(Om)
    out = {}
    for i, j in itertools.combinations(range(n), 2):
        K = [k for k in range(n) if k not in (i, j)]
        A = Om[K].T
        out[(i, j)] = A @ np.linalg.solve(A.T @ A, A.T)
    return out


def main() -> None:
    rng = np.random.default_rng(SEED)
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    rows, checks = [], []

    # ---------------- K1, K2
    f_k1, f_k2, k2_rows, k2_ctrl_out = [], [], [], 0
    for gname in GROUPS:
        Mx, C, N, Om = coxeter(gname, groups)
        Wg = np.linalg.inv(C)
        worst, zeros, total = lemma_coefficients(Wg)
        if worst < -1e-12:
            f_k1.append([gname, worst])
        Q = face_projectors(Om)
        pairs = list(Q)
        n = len(N)
        min_margin, fails, ctrl_out = np.inf, 0, 0
        for trial in range(2200):
            c = np.exp(rng.uniform(np.log(1e-3), np.log(1e3), size=len(pairs)))
            if trial >= 2000:
                c[rng.random(len(pairs)) < 0.35] = 1e-6
            Nc = sum(ci * Q[p] for ci, p in zip(c, pairs))
            ev, U = np.linalg.eigh(Nc)
            v = U[:, -1]
            s = N @ v
            if s.sum() < 0:
                v, s = -v, -s
            margin = float(s.min() / np.linalg.norm(v))
            min_margin = min(min_margin, margin)
            if margin <= 1e-12:
                fails += 1
                if len(f_k2) < 12:
                    f_k2.append([gname, trial, margin])
            vf = U[:, 0]                      # control: the fastest symmetric drawing
            sf = N @ vf
            if sf.sum() < 0:
                sf = -sf
            ctrl_out += int(sf.min() <= 1e-12)
        k2_ctrl_out += ctrl_out
        k2_rows.append({"group": gname, "rank": n, "lemma_worst": worst, "lemma_zero_coefficients": zeros, "lemma_coefficients": total,
                        "trials": 2200, "fails": fails, "min_margin": min_margin, "control_outside": ctrl_out})
        log(f"K1/K2 {gname}: lemma worst {worst:.3e} ({zeros}/{total} zero); K2 fails {fails}, min margin {min_margin:.3e}; control outside {ctrl_out}")
    # K1 control: random 'Gram' matrices with some positive off-diagonal entries
    ctrl_neg = 0
    for _ in range(200):
        A = rng.standard_normal((5, 5))
        G = A @ A.T + 0.5 * np.eye(5)
        d = np.sqrt(np.diag(G))
        G = G / np.outer(d, d)
        if np.all(G - np.diag(np.diag(G)) <= 0):
            continue
        worst, _, _ = lemma_coefficients(np.linalg.inv(G))
        ctrl_neg += int(worst < -1e-9)
    checks.append({"check": "K1", "statement": "projection coefficients of fundamental weights onto face spans are >= 0 (all groups rank 3-8)",
                   "cases_checked": len(GROUPS), "held": not f_k1, "failures": f_k1, "control_random_matrices_with_negative": ctrl_neg})
    checks.append({"check": "K2", "statement": "omnisnub: top eigenvector of N = sum c_ij Q_ij lies inside the chamber, every weighting",
                   "cases_checked": 2200 * len(GROUPS), "held": not f_k2, "failures": f_k2, "control_fastest_outside": k2_ctrl_out})

    # ---------------- K3: omnisnub orbits, chamber versus network
    f_k3, k3_rows = [], []
    for gname, nw in (("A3", 10), ("B3", 10), ("H3", 10), ("A4", 10), ("D4", 10), ("A5", 3)):
        Mx, C, N, Om = coxeter(gname, groups)
        W = b.coxeter_elements(N)
        Wp = W[np.linalg.det(W) > 0]
        x0 = (rng.uniform(0.5, 1.5, size=len(N)) @ Om)
        x0 /= np.linalg.norm(x0)
        X = Wp @ x0
        idx0 = int(np.argmin(np.linalg.norm(X - x0, axis=1)))
        sh = o.Shape(f"{gname}+ omnisnub", X)
        ok_all, in_c, conv_n = True, 0, 0
        for _ in range(nw):
            w = np.exp(rng.uniform(np.log(1e-2), np.log(1e2), size=sh.kinds))
            r = sh.evaluate(w)
            R = r["R"]
            bseed = R[idx0]
            s = N @ bseed
            if s.sum() < 0:
                R, s = -R, -s
            inside = bool(s.min() > 1e-12 * np.linalg.norm(bseed))
            conv = sh.convex_copy(R)
            in_c += int(inside)
            conv_n += int(conv)
            if not (inside and conv):
                ok_all = False
                f_k3.append([sh.name, w.tolist(), inside, conv])
        # control: reflect the last seed across wall 0; same labelling
        bseed = R[idx0]
        bref = bseed - 2 * (bseed @ N[0]) * N[0]
        Dref = Wp @ bref
        ctrl_differs = not sh.convex_copy(Dref)
        if not ctrl_differs:
            f_k3.append([sh.name, "control did not differ"])
        k3_rows.append({"shape": sh.name, "corners": sh.V, "edges": int(len(sh.E)), "kinds": sh.kinds, "weightings": nw,
                        "inside_chamber": in_c, "convex_copy": conv_n, "control_differs": ctrl_differs})
        log(f"K3 {sh.name}: V={sh.V} E={len(sh.E)} kinds={sh.kinds}; inside {in_c}/{nw}, convex {conv_n}/{nw}, control differs {ctrl_differs}")
    checks.append({"check": "K3", "statement": "omnisnub orbits: the drawing lies in the chamber and has exactly the network; reflected seed does not",
                   "cases_checked": sum(r["weightings"] for r in k3_rows), "held": not f_k3, "failures": f_k3[:12]})

    # ---------------- K4: the arc rule
    f_k4, k4_rows = [], []
    hurwitz, snub = b.cell600()
    for name, X in (("grand antiprism", b.grand_antiprism()[0]), ("snub 24-cell", snub)):
        sh = o.Shape(name, X)
        if sh.Qo.shape[1] != 2:
            f_k4.append([name, "field space not 2-dimensional", sh.Qo.shape[1]])
            continue
        # single-kind vectors in doubled angle: u_k = -(a_k, b_k) from the traceless part
        U = []
        for Qk in sh.Qk:
            a_, b_ = (Qk[0, 0] - Qk[1, 1]) / 2, Qk[0, 1]
            U.append(np.array([-a_, -b_]))
        # a kind whose 2 x 2 block is a multiple of the identity has no direction (amendment 2: the first run gave it one)
        big = max(np.linalg.norm(u) for u in U)
        U = [u for u in U if np.linalg.norm(u) > 1e-9 * big]
        ang = [math.atan2(u[1], u[0]) for u in U]
        # the cone of the u_k: find the smallest arc containing all of them
        base = ang[0]
        rel = sorted(((a - base + math.pi) % (2 * math.pi)) - math.pi for a in ang)
        span = rel[-1] - rel[0]
        pointed = span < math.pi
        lo2, hi2 = base + rel[0], base + rel[-1]          # doubled angles
        arc = (lo2 / 2, hi2 / 2)                          # drawing angles (mod pi)
        # convex-copy range at 360 directions
        F1 = sh.Qo[:, 0].reshape(sh.V, sh.d)
        F2 = sh.Qo[:, 1].reshape(sh.V, sh.d)
        thetas = np.linspace(0, np.pi, 360, endpoint=False)
        conv = []
        for t in thetas:
            D = np.cos(t) * F1 + np.sin(t) * F2
            conv.append(sh.convex_copy(D / np.linalg.norm(D, axis=1).max()))
        conv = np.array(conv)

        def in_arc(t):
            d2 = ((2 * t - lo2 + math.pi) % (2 * math.pi)) - math.pi
            return -1e-9 <= d2 <= (hi2 - lo2) + 1e-9

        inside_grid = [i for i, t in enumerate(thetas) if in_arc(t) and in_arc(t + np.pi)] if False else [i for i, t in enumerate(thetas) if in_arc(t) or in_arc(t - np.pi)]
        arc_convex = bool(pointed and all(conv[i] for i in inside_grid))
        # random weightings
        out_arc = 0
        for _ in range(2000):
            w = np.exp(rng.uniform(np.log(1e-3), np.log(1e3), size=sh.kinds))
            mu, Z = np.linalg.eigh(sum(wk * Qk for wk, Qk in zip(w, sh.Qk)))
            z = Z[:, 0]
            t = math.atan2(z[1], z[0]) % math.pi
            if not (in_arc(t) or in_arc(t - math.pi)):
                out_arc += 1
        if out_arc:
            f_k4.append([name, "drawings outside the arc", out_arc])
        if not arc_convex:
            f_k4.append([name, "arc leaves the convex range", pointed])
        k4_rows.append({"shape": name, "kinds": sh.kinds, "arc_deg": [math.degrees(arc[0]) % 180, math.degrees(arc[1]) % 180],
                        "arc_width_deg": math.degrees(span / 2), "pointed": pointed, "grid_in_arc": len(inside_grid),
                        "convex_directions": int(conv.sum()), "arc_convex": arc_convex, "random_outside_arc": out_arc})
        log(f"K4 {name}: arc width {math.degrees(span / 2):.2f} deg over {len(inside_grid)} grid directions; convex directions {int(conv.sum())}/360; arc convex {arc_convex}; outside arc {out_arc}")
    checks.append({"check": "K4", "statement": "2-dimensional field spaces: drawings stay on the single-kind arc, and the arc is convex",
                   "cases_checked": len(k4_rows), "held": not f_k4 and len(k4_rows) == 2, "failures": f_k4})

    # ---------------- K5: acute edges on Catalan solids
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    cols = ["shape"] + [f"x{k}" for k in range(1, 9)]
    vt = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    from collections import defaultdict
    coords = defaultdict(list)
    for i in range(len(vt["shape"])):
        coords[vt["shape"][i]].append([vt[f"x{k}"][i] for k in range(1, 9)])
    f_k5, k5_rows = [], []
    for sid in ("3d-0004", "3d-0005", "3d-0008", "3d-0009", "3d-0010", "3d-0011", "3d-0012", "3d-0013", "3d-0014", "3d-0015", "3d-0016"):
        Xp = np.array([row[:3] for row in coords[sid]], dtype=float)
        Xd = b.polar_dual(Xp - Xp.mean(axis=0))
        sh = o.Shape(f"dual of {shapes[sid]['name']}", Xd)
        cosines = np.einsum("ij,ij->i", sh.X[sh.E[:, 0]], sh.X[sh.E[:, 1]]) / (np.linalg.norm(sh.X[sh.E[:, 0]], axis=1) * np.linalg.norm(sh.X[sh.E[:, 1]], axis=1))
        one_dim = all(fd == 1 for fd in sh.fixdims)
        acute = bool(cosines.min() > 0)
        neg = 0
        for _ in range(500):
            w = np.exp(rng.uniform(np.log(1e-3), np.log(1e3), size=sh.kinds))
            R = sh.evaluate(w)["R"]
            cs = np.einsum("ij,ij->i", R, sh.X) / np.einsum("ij,ij->i", sh.X, sh.X)
            if not (np.all(cs > 1e-12) or np.all(cs < -1e-12)):
                neg += 1
        if not (one_dim and acute and neg == 0):
            f_k5.append([sh.name, one_dim, float(cosines.min()), neg])
        k5_rows.append({"shape": sh.name, "corner_kinds": len(sh.fixdims), "one_dim": one_dim, "min_edge_cosine": float(cosines.min()),
                        "max_edge_angle_deg": float(np.degrees(np.arccos(cosines.min()))), "weightings_with_a_sign_change": neg})
        log(f"K5 {sh.name}: kinds {len(sh.fixdims)}, 1-dim {one_dim}, max edge angle {np.degrees(np.arccos(cosines.min())):.1f} deg, sign changes {neg}/500")
    checks.append({"check": "K5", "statement": "Catalans: edges subtend < 90 degrees, per-kind scalars positive at every weighting",
                   "cases_checked": len(k5_rows), "held": not f_k5, "failures": f_k5})

    # ---------------- K6: T_h orbits
    cube = np.array([[x, y, z] for x in (1., -1.) for y in (1., -1.) for z in (1., -1.)])
    T = b.rotations(cube[np.prod(cube, axis=1) > 0])
    Th = np.concatenate([T, -T])
    x = rng.standard_normal(3)
    x /= np.linalg.norm(x)
    sh = o.Shape("T_h orbit", Th @ x)
    nonconv = 0
    for _ in range(200):
        w = np.exp(rng.uniform(np.log(1e-3), np.log(1e3), size=sh.kinds))
        nonconv += int(not sh.convex_copy(sh.evaluate(w)["R"]))
    checks.append({"check": "K6", "statement": "random T_h orbit: convex copy at every weighting (less sure)", "cases_checked": 200,
                   "held": nonconv == 0, "failures": [nonconv] if nonconv else []})
    log(f"K6 T_h orbit: kinds {sh.kinds}; non-convex drawings {nonconv}/200")

    pq.write_table(pa.Table.from_pylist(k2_rows), OUT / "convexity_groups.parquet")
    (OUT / "convexity_checks.json").write_text(json.dumps({"checks": checks, "k3": k3_rows, "k4": k4_rows, "k5": k5_rows}, indent=1, default=float))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:3])
    log("done")


if __name__ == "__main__":
    main()
