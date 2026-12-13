"""Amendment 1 of docs/symmetry/convexity-predictions.md: KA1 (the grand antiprism's drawing leaves the convex range at the end of
its arc), KA2 (does P hold there? read) and KA3 (Catalan edges between different corner kinds are acute).

Also a read on a log-scale grid of the grand antiprism's weights: where the drawing is a convex copy and where P holds.
Writes data/symmetry/convexity_amendment.json and convexity_logmap.parquet. Single process.
Run: OMP_NUM_THREADS=1 uv run python scripts/convexity_amendment.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
import beyond_data as b  # noqa: E402
import open_data as o  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


def main() -> None:
    ga = o.Shape("grand antiprism", b.grand_antiprism()[0])
    F1 = ga.Qo[:, 0].reshape(ga.V, ga.d)
    F2 = ga.Qo[:, 1].reshape(ga.V, ga.d)

    def angle(R):
        a = math.degrees(math.atan2(float(np.sum(R * F2)), float(np.sum(R * F1)))) % 180.0
        return a

    # the convex range at 0.25-degree resolution near its ends, from exact hulls
    def convex_at(deg):
        t = math.radians(deg)
        D = math.cos(t) * F1 + math.sin(t) * F2
        return ga.convex_copy(D / np.linalg.norm(D, axis=1).max())
    grid = [x / 4 for x in range(0, 720)]
    conv = {}
    for g in grid:
        if 10 <= g <= 100:
            conv[g] = convex_at(g)
    inside = [g for g, c in conv.items() if c]
    crange = (min(inside), max(inside))
    log(f"convex range (0.25-degree steps): {crange}")

    # single-kind directions
    single = []
    for k, Qk in enumerate(ga.Qk):
        mu, Z = np.linalg.eigh(Qk)
        z = Z[:, 0]
        single.append(math.degrees(math.atan2(z[1], z[0])) % 180.0)
    kend = int(np.argmin([abs(s - 91.1) for s in single]))
    log(f"single-kind drawing angles {[round(s, 2) for s in single]}; kind at the 91-degree end: {kend}")

    # join kind and ring vector for describing failures
    join, ringlab = None, None
    for k in range(ga.kinds):
        rest = ga.E[ga.ek != k]
        A = sp.coo_matrix((np.ones(len(rest)), (rest[:, 0], rest[:, 1])), shape=(ga.V, ga.V))
        nc, lab = connected_components(A + A.T, directed=False)
        if nc == 2:
            join, ringlab = k, lab
    s = np.where(ringlab == 0, 1.0, -1.0)
    s /= np.linalg.norm(s)

    # KA1, KA2: walk to the arc's end
    walk, f_ka1 = [], []
    for eps in (1e-1, 1e-2, 1e-3, 1e-4):
        w = np.full(ga.kinds, eps)
        w[kend] = 1.0
        r = ga.evaluate(w)
        a = angle(r["R"])
        cv = ga.convex_copy(r["R"])
        in_range = crange[0] - 0.25 <= a <= crange[1] + 0.25
        ring_share = float(np.linalg.norm(r["low"].T @ s) ** 2 / r["low"].shape[1])
        walk.append({"eps": eps, "w": w.tolist(), "angle_deg": a, "in_convex_range": in_range, "convex_copy": cv, "P": r["P"],
                     "lambda_2": r["lambda_2"], "mult": r["mult"], "mu_sym": r["mu_sym"], "slowest_on_ring_pattern": ring_share})
        log(f"KA1 eps={eps:g}: angle {a:.3f} deg, in range {in_range}, convex {cv}; P {r['P']} (lambda2 {r['lambda_2']:.5f}, mult {r['mult']}, mu_sym {r['mu_sym']:.5f}, ring share {ring_share:.3f})")
        if cv != in_range and abs(a - crange[1]) > 0.5 and abs(a - crange[0]) > 0.5:
            f_ka1.append(["convexity disagrees with the range", eps, a, cv])
    angles = [x["angle_deg"] for x in walk]
    if not (all(np.diff(angles) > -1e-9) and abs(angles[-1] - max(single[kend], 0)) < 1.0):
        f_ka1.append(["walk does not approach the arc end", angles, single[kend]])
    if not any(not x["convex_copy"] for x in walk):
        f_ka1.append(["no non-convex drawing found on the walk"])

    # read: log-scale map, w = (10^a, 10^b, 10^c) with the end kind fixed at 1
    others = [k for k in range(ga.kinds) if k != kend]
    lmap = []
    exps = np.linspace(-4, 2, 49)
    for ea in exps:
        for eb in exps:
            w = np.ones(ga.kinds)
            w[others[0]], w[others[1]] = 10 ** ea, 10 ** eb
            r = ga.evaluate(w)
            a = angle(r["R"])
            lmap.append({"log_w_" + str(others[0]): float(ea), "log_w_" + str(others[1]): float(eb), "angle_deg": a,
                         "convex_by_range": bool(crange[0] - 1e-9 <= a <= crange[1] + 1e-9), "P": r["P"], "lambda_2": r["lambda_2"],
                         "mult": r["mult"], "mu_sym": r["mu_sym"]})
    # verify the range classification with exact hulls at 40 spread points
    rng = np.random.default_rng(7)
    picks = rng.choice(len(lmap), 40, replace=False)
    mism = 0
    for i in picks:
        row = lmap[i]
        w = np.ones(ga.kinds)
        w[others[0]], w[others[1]] = 10 ** row["log_w_" + str(others[0])], 10 ** row["log_w_" + str(others[1])]
        cv = ga.convex_copy(ga.evaluate(w)["R"])
        row["convex_exact"] = cv
        if cv != row["convex_by_range"] and abs(row["angle_deg"] - crange[1]) > 0.3 and abs(row["angle_deg"] - crange[0]) > 0.3:
            mism += 1
    n_nonconv = sum(not r["convex_by_range"] for r in lmap)
    n_P_nonconv = sum(r["P"] and not r["convex_by_range"] for r in lmap)
    n_conv_notP = sum(r["convex_by_range"] and not r["P"] for r in lmap)
    log(f"log map: {len(lmap)} weightings; non-convex {n_nonconv}; P with non-convex drawing {n_P_nonconv}; convex but not P {n_conv_notP}; exact-hull mismatches {mism}/40")

    # KA3: Catalans, edges between different corner kinds
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    cols = ["shape"] + [f"x{k}" for k in range(1, 9)]
    vt = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = defaultdict(list)
    for i in range(len(vt["shape"])):
        coords[vt["shape"][i]].append([vt[f"x{k}"][i] for k in range(1, 9)])
    f_ka3, ka3 = [], []
    for sid in ("3d-0004", "3d-0005", "3d-0008", "3d-0009", "3d-0010", "3d-0011", "3d-0012", "3d-0013", "3d-0014", "3d-0015", "3d-0016"):
        Xp = np.array([row[:3] for row in coords[sid]], dtype=float)
        sh = o.Shape(f"dual of {shapes[sid]['name']}", b.polar_dual(Xp - Xp.mean(axis=0)))
        u, v = sh.E[:, 0], sh.E[:, 1]
        cos = np.einsum("ij,ij->i", sh.X[u], sh.X[v]) / (np.linalg.norm(sh.X[u], axis=1) * np.linalg.norm(sh.X[v], axis=1))
        between = sh.ck[u] != sh.ck[v]
        worst_between = float(np.degrees(np.arccos(cos[between].min()))) if between.any() else None
        worst_within = float(np.degrees(np.arccos(cos[~between].min()))) if (~between).any() else None
        ka3.append({"shape": sh.name, "max_between_kinds_deg": worst_between, "max_within_kind_deg": worst_within})
        if worst_between is None or worst_between >= 90 - 1e-9:
            f_ka3.append([sh.name, worst_between])
        log(f"KA3 {sh.name}: between kinds up to {worst_between}, within a kind up to {worst_within}")

    checks = [{"check": "KA1", "statement": "grand antiprism: the drawing leaves the convex range at the end of its arc (not a convex copy)",
               "held": not f_ka1, "failures": f_ka1},
              {"check": "KA3", "statement": "Catalans: edges between different corner kinds subtend < 90 degrees", "cases_checked": len(ka3),
               "held": not f_ka3, "failures": f_ka3}]
    (OUT / "convexity_amendment.json").write_text(json.dumps({"checks": checks, "convex_range_deg": crange, "single_kind_angles_deg": single,
                                                              "end_kind": kend, "join_kind": join, "walk": walk, "ka3": ka3,
                                                              "logmap_summary": {"weightings": len(lmap), "non_convex": n_nonconv,
                                                                                 "P_with_non_convex_drawing": n_P_nonconv,
                                                                                 "convex_but_not_P": n_conv_notP, "exact_hull_mismatches_of_40": mism}},
                                                             indent=1, default=float))
    pq.write_table(pa.Table.from_pylist(lmap), OUT / "convexity_logmap.parquet")
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["failures"][:3])
    log("done")


if __name__ == "__main__":
    main()
