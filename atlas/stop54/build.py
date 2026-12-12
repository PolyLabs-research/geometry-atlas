"""Stop 54 build: harmonic analysis on Euclidean spaces. Writes data/fourier/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.special import j1

from atlas.fourier import (cartan, circle_count, circle_count_exact, enumerate_norms, gauss_sum, hermite_function, polygon_area, polygon_edges, polygon_ft,
                           polygon_ft_quadrature, theta)

OUT = Path("data/fourier")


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
    exp = json.load(open("data/expected/stop-54.json"))

    # ---- 1. theta functions
    grams = {f"Z{n}": np.eye(n) for n in range(1, 9)}
    grams.update({"A2": cartan("A", 2), "A3": cartan("A", 3), "D4": cartan("D", 4), "E6": cartan("E", 6), "E7": cartan("E", 7), "E8": cartan("E", 8)})
    trow, R = [], 17.0
    for name, G in grams.items():
        Gd = np.linalg.inv(G)
        nL, nD = enumerate_norms(G, R), enumerate_norms(Gd, R)
        det = float(np.linalg.det(G))
        n = len(G)
        for t in exp["H1"]["t"]:
            lhs = theta(nL, t)
            rhs = det ** -0.5 * t ** (-n / 2) * theta(nD, 1 / t)
            trow.append({"lattice": name, "dim": n, "t": t, "theta_L": lhs, "poisson_side": rhs, "relative_difference": abs(lhs - rhs) / lhs, "gram_det": det,
                         "min_norm": float(np.sort(nL)[1]), "minimal_vectors": int(np.sum(np.abs(nL - np.sort(nL)[1]) < 1e-9)),
                         "dual_min_norm": float(np.sort(nD)[1]), "dual_minimal_vectors": int(np.sum(np.abs(nD - np.sort(nD)[1]) < 1e-9)), "points_L": len(nL), "points_dual": len(nD)})
        if name == "E8":
            vals, cnt = np.unique(np.round(nL).astype(int), return_counts=True)
            log["e8_shells"] = {str(int(v)): int(c) for v, c in zip(vals, cnt) if 0 < v <= 16}
        print(f"    {name}: {len(nL)} and {len(nD)} points [{time.time() - t0:.0f}s]", flush=True)
    write(trow, OUT / "theta.parquet")

    # ---- 2. Gauss circle
    log["circle_counts"] = {str(r): circle_count_exact(r) for r in (10, 100, 1000)}
    crow = []
    for R0 in (100, 1000, 10000, 100000):
        rs = np.linspace(R0, 2 * R0, 1000)
        P = np.array([circle_count(r) - math.pi * r * r for r in rs])
        crow.append({"R": R0, "rms_error": float(np.sqrt((P ** 2).mean())), "largest_error": float(np.abs(P).max()), "mean_error": float(P.mean())})
        print(f"    circle R = {R0} [{time.time() - t0:.0f}s]", flush=True)
    write(crow, OUT / "gauss_circle.parquet")
    log["circle_rms_slope"] = float(np.polyfit(np.log([r["R"] for r in crow]), np.log([r["rms_error"] for r in crow]), 1)[0])

    # ---- 3. polygon transforms
    rng = np.random.default_rng(54)
    prow, drow = [], []
    for sid in exp["H3"]["polygons"]:
        V = coordinates(sid, 2)
        V = V - V.mean(axis=0)
        V = V / np.linalg.norm(V, axis=1).mean()
        n = len(V)
        xi = rng.uniform(-5, 5, size=(150, 2))
        xi = xi[np.linalg.norm(xi, axis=1) <= 5][:100]
        cf, qd = polygon_ft(V, xi), polygon_ft_quadrature(V, xi)
        _, a, b, m, L, nrm = polygon_edges(V)
        ang = np.sort(np.mod(np.concatenate([np.arctan2(nrm[:, 1], nrm[:, 0]), np.arctan2(-nrm[:, 1], -nrm[:, 0])]), 2 * np.pi))
        ang = np.unique(np.round(ang, 12))
        normal = ang[0]
        generic = (ang[0] + ang[1]) / 2
        env = {}
        for label, th in (("edge normal", normal), ("generic", generic)):
            u = np.array([math.cos(th), math.sin(th)])
            ms = []
            for s in (100, 1000, 10000):
                ss = np.linspace(s, 1.1 * s, 4001)
                ms.append(float(np.abs(polygon_ft(V, ss[:, None] * u[None, :])).max()))
            env[label] = (ms, float(np.polyfit(np.log([100, 1000, 10000]), np.log(ms), 1)[0]))
        prow.append({"shape": sid, "sides": n, "points": len(xi), "largest_difference": float(np.abs(cf - qd).max()), "area": polygon_area(V),
                     "ft_near_zero": float(polygon_ft(V, np.array([[1e-7, 0.0]]))[0].real), "edge_normal_slope": env["edge normal"][1], "generic_slope": env["generic"][1],
                     "edge_normal_envelopes": json.dumps(env["edge normal"][0]), "generic_envelopes": json.dumps(env["generic"][0])})
        th = np.linspace(0, 2 * np.pi, 721)[:-1]
        U = np.stack([np.cos(th), np.sin(th)], 1)
        drow.append({"shape": sid, "sides": n, "largest_difference_from_disk": float(np.abs(polygon_ft(V, U) - j1(2 * np.pi)).max())})
    write(prow, OUT / "polygon_transforms.parquet")
    write(drow, OUT / "polygon_to_disk.parquet")
    sel = [r for r in drow if r["sides"] in (12, 16, 20, 24)]
    log["disk_slope"] = float(np.polyfit(np.log([r["sides"] for r in sel]), np.log([r["largest_difference_from_disk"] for r in sel]), 1)[0])
    print(f"  polygons done [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Hermite functions
    x = np.linspace(-12, 12, 4801)
    h = x[1] - x[0]
    xi = np.linspace(-3, 3, 50)
    hrow = []
    for n in exp["H4"]["n"]:
        f = hermite_function(n, x)
        F = (f[None, :] * np.exp(-2j * np.pi * np.outer(xi, x))).sum(1) * h
        want = (-1j) ** n * hermite_function(n, xi)
        norm = (f * f).sum() * h
        dx = math.sqrt((x * x * f * f).sum() * h / norm)
        Fg = (f[None, :] * np.exp(-2j * np.pi * np.outer(x, x))).sum(1) * h
        dxi = math.sqrt(float((x * x * np.abs(Fg) ** 2).sum() * h / ((np.abs(Fg) ** 2).sum() * h)))
        hrow.append({"n": n, "eigen_error": float(np.abs(F - want).max() / np.abs(f).max()), "dx_dxi": dx * dxi})
    write(hrow, OUT / "hermite.parquet")

    # ---- 5. Gauss sums
    grow = []
    for n in range(1, exp["H5"]["n_max"] + 1):
        g = gauss_sum(n)
        want = {0: (1 + 1j) * math.sqrt(n), 1: math.sqrt(n), 2: 0, 3: 1j * math.sqrt(n)}[n % 4]
        grow.append({"n": n, "real": g.real, "imag": g.imag, "relative_difference": abs(g - want) / math.sqrt(n)})
    write(grow, OUT / "gauss_sums.parquet")
    print(f"  done [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
