"""Stop 46 build: biology and other natural sciences. Writes data/biology/."""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from scipy.spatial import cKDTree

from atlas.biology import capsid, moran_fixation_exact, sunflower, unrooted_trees, wright_fisher_fixation
from atlas.integraleq import solid_faces

OUT = Path("data/biology")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def main():
    t0 = time.time()
    log = {}
    OUT.mkdir(parents=True, exist_ok=True)
    exp = json.load(open("data/expected/stop-46.json"))

    # ---- 1. capsids
    ico = coordinates("3d-0006", 3)
    ico = ico - ico.mean(axis=0)
    faces = solid_faces(ico)
    crow = []
    for c in exp["B1"]["capsids"]:
        P, tri = capsid(ico, faces, c["h"], c["k"])
        E = {tuple(sorted((a, b))) for t in tri for a, b in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2]))}
        deg = np.bincount(np.array(list(E)).ravel(), minlength=len(P))
        crow.append({"h": c["h"], "k": c["k"], "T": c["T"], "corners": len(P), "edges": len(E), "triangles": len(tri), "corners_with_five": int((deg == 5).sum()),
                     "corners_with_six": int((deg == 6).sum()), "other_degrees": int(((deg != 5) & (deg != 6)).sum()), "stop38_corners": c["stop38_corners"]})
    write(crow, OUT / "capsids.parquet")
    print(f"  capsids {[(r['h'], r['k'], r['T'], r['corners'], r['edges'], r['triangles'], r['corners_with_five'], r['other_degrees']) for r in crow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. sunflower
    fib = [1, 2]
    while fib[-1] < 10000:
        fib.append(fib[-1] + fib[-2])
    phi = (1 + 5 ** 0.5) / 2
    srow = []
    for label, ang in (("golden angle", 360 * (2 - phi)), ("137.3 degrees (not predicted)", 137.3), ("137.6 degrees (not predicted)", 137.6)):
        X = sunflower(3000, ang)
        d, idx = cKDTree(X).query(X, k=2)
        nn = idx[:, 1]
        diffs = np.abs(nn - np.arange(3000))[49:]
        uniq = sorted(set(int(x) for x in diffs))
        srow.append({"angle": label, "seeds_checked": int(len(diffs)), "share_fibonacci": float(np.isin(diffs, fib).mean()), "differences_seen": json.dumps(uniq),
                     "smallest_nearest_distance": float(d[49:, 1].min())})
    write(srow, OUT / "sunflower.parquet")
    print(f"  sunflower {[(r['angle'], r['share_fibonacci'], r['differences_seen']) for r in srow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Lotka-Volterra, SIR
    lrow = []
    for x0 in (1.01, 1.5, 2.0, 3.0):
        V = lambda x, y: x - math.log(x) + y - math.log(y)
        ev = lambda t, z: z[1] - 1.0
        ev.direction = 1
        sol = solve_ivp(lambda t, z: [z[0] * (1 - z[1]), z[1] * (z[0] - 1)], (0, 400), [x0, 1.0], method="DOP853", rtol=1e-13, atol=1e-15, events=ev, dense_output=True)
        times = sol.t_events[0]
        period = float(np.mean(np.diff(times))) if len(times) > 2 else None
        tt = np.linspace(0, min(400, 50 * period), 20001)
        Z = sol.sol(tt)
        v0 = V(x0, 1.0)
        drift = float(np.abs(np.array([V(a, b) for a, b in Z.T]) - v0).max() / v0)
        lrow.append({"start_x": x0, "period": period, "largest_relative_change_of_the_invariant": drift})
    write(lrow, OUT / "lotka_volterra.parquet")
    I0 = 1e-6
    peak = lambda t, z: 2 * z[0] * z[1] - z[1]
    peak.direction = -1
    sol = solve_ivp(lambda t, z: [-2 * z[0] * z[1], 2 * z[0] * z[1] - z[1]], (0, 300), [1 - I0, I0], method="DOP853", rtol=1e-13, atol=1e-16, events=peak)
    log["sir"] = {"S_at_peak": float(sol.y_events[0][0][0]), "I_at_peak": float(sol.y_events[0][0][1]), "final_size": float(1 - sol.y[0, -1]), "I_at_end": float(sol.y[1, -1])}
    print(f"  LV {lrow}; SIR {log['sir']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. fixation
    mo = moran_fixation_exact(10, Fraction(11, 10))
    wf0 = wright_fisher_fixation(100, 0.0)
    wf1 = wright_fisher_fixation(100, 0.01)
    log["fixation"] = {"moran_exact": f"{mo.numerator}/{mo.denominator}", "moran_formula": exp["B4"]["moran"], "wright_fisher_neutral": float(wf0[1]),
                       "wright_fisher_s_0_01": float(wf1[1]), "kimura": exp["B4"]["kimura"], "ratio": float(wf1[1] / exp["B4"]["kimura"])}

    # ---- 5. Murray
    pts = {"source": np.array([0.0, 0.0]), "a": np.array([-1.0, 3.0]), "b": np.array([1.0, 3.0])}
    flows = {"source": 2.0, "a": 1.0, "b": 1.0}

    def cost(v):
        j = v[:2]
        r = {"source": math.exp(v[2]), "a": math.exp(v[3]), "b": math.exp(v[4])}
        return sum(np.linalg.norm(pts[k] - j) * (flows[k] ** 2 / r[k] ** 4 + r[k] ** 2) for k in pts)

    res = minimize(cost, np.array([0.2, 1.0, 0.0, 0.0, 0.0]), method="BFGS", options={"gtol": 1e-12, "maxiter": 10000})
    res = minimize(cost, res.x, method="Nelder-Mead", options={"xatol": 1e-13, "fatol": 1e-15, "maxiter": 200000, "maxfev": 400000})
    j = res.x[:2]
    r0, r1, r2 = np.exp(res.x[2:])
    u_parent = (j - pts["source"]) / np.linalg.norm(j - pts["source"])
    ua = (pts["a"] - j) / np.linalg.norm(pts["a"] - j)
    ub = (pts["b"] - j) / np.linalg.norm(pts["b"] - j)
    log["murray"] = {"junction": j.tolist(), "radii": [float(r0), float(r1), float(r2)], "daughter_over_parent": float((r1 + r2) / 2 / r0),
                     "murray_cube_law_error": float(r0 ** 3 - r1 ** 3 - r2 ** 3), "half_angle_degrees": float(np.degrees(np.arccos(np.clip(u_parent @ ua, -1, 1)))),
                     "angle_between_daughters": float(np.degrees(np.arccos(np.clip(ua @ ub, -1, 1))))}
    print(f"  fixation {log['fixation']}; Murray {log['murray']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. trees
    trow = []
    for n in range(3, 9):
        ts = unrooted_trees(n)
        trow.append({"leaves": n, "trees_built": len(ts), "distinct_by_splits": len(set(ts)), "stop40_topologies": exp["B6"]["stop40_topologies"][str(n)], "double_factorial": exp["B6"]["unrooted_trees"][str(n)]})
    write(trow, OUT / "trees.parquet")
    print(f"  trees {[(r['leaves'], r['trees_built'], r['distinct_by_splits']) for r in trow]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
