"""Stop 43 build: statistics. Writes data/statistics/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.statistics import chi_square, gegenbauer_sums, marchenko_pastur_cdf, monomial_strength

OUT = Path("data/statistics")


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
    load = lambda p: pq.read_table(p).to_pylist()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(43)
    exp = json.load(open("data/expected/stop-43.json"))

    # ---- 1. designs
    drow = []
    for g in load("data/globalanalysis/graph_spectra.parquet"):
        X = coordinates(g["shape"], g["dim"])
        X = X - X.mean(axis=0)
        X = X / np.linalg.norm(X, axis=1, keepdims=True)
        sums = gegenbauer_sums(X, 13)
        t = next((k for k, s in enumerate(sums, 1) if abs(s) > 1e-10), 14) - 1
        mono = monomial_strength(X, 7) if g["dim"] == 3 else None
        drow.append({"polytope": g["name"], "dim": g["dim"], "points": len(X), "strength": t, "first_nonzero_sum": sums[t] if t < 13 else None,
                     "largest_sum_below": float(max(abs(s) for s in sums[:t])) if t > 0 else None, "strength_by_monomials": mono})
    write(drow, OUT / "designs.parquet")
    print(f"  designs {[(r['polytope'], r['strength'], r['strength_by_monomials']) for r in drow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. Cramer-Rao
    R = 200_000
    normal = rng.normal(size=(R, 10)).mean(axis=1)
    expo = 9 / rng.exponential(size=(R, 10)).sum(axis=1)
    med = np.empty(20_000)
    for i in range(0, 20_000, 1000):
        med[i:i + 1000] = np.median(rng.standard_cauchy(size=(1000, 1001)), axis=1)
    crow = [{"quantity": "variance of the mean of 10 normals", "value": float(normal.var()), "expected": 0.1},
            {"quantity": "variance of 9/(sum of 10 exponentials)", "value": float(expo.var()), "expected": 0.125},
            {"quantity": "mean of 9/(sum of 10 exponentials)", "value": float(expo.mean()), "expected": 1.0},
            {"quantity": "efficiency of the Cauchy median of 1,001: (2/n)/variance", "value": float((2 / 1001) / med.var()), "expected": 8 / math.pi ** 2}]
    write(crow, OUT / "cramer_rao.parquet")

    # ---- 3. bootstrap
    x = rng.exponential(size=30)
    boots = x[rng.integers(0, 30, size=(100_000, 30))].mean(axis=1)
    ideal = math.sqrt(((x - x.mean()) ** 2).mean() / 30)
    cover = 0
    for _ in range(2000):
        s = rng.exponential(size=20)
        b = s[rng.integers(0, 20, size=(2000, 20))].mean(axis=1)
        lo, hi = np.quantile(b, [0.025, 0.975])
        cover += lo <= 1.0 <= hi
    log["bootstrap"] = {"standard_deviation_over_resamples": float(boots.std()), "ideal": ideal, "ratio": float(boots.std() / ideal), "coverage": cover / 2000,
                        "coverage_standard_error": math.sqrt((cover / 2000) * (1 - cover / 2000) / 2000)}
    print(f"  Cramer-Rao {[(r['quantity'][:26], r['value']) for r in crow]}; bootstrap {log['bootstrap']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. dice
    shapes = {s["name"]: s for s in load("data/coxeter/shapes.parquet") if s["name"]}
    qrow = []
    for name in ("tetrahedron", "cube", "octahedron", "dodecahedron", "icosahedron"):
        k = int(shapes[name]["f_vector"][-1])
        counts = rng.multinomial(60, [1 / k] * k, size=100_000)
        X2 = chi_square(counts, 60)
        qrow.append({"die": name, "faces": k, "mean": float(X2.mean()), "standard_error_of_the_mean": float(X2.std() / math.sqrt(len(X2))), "variance": float(X2.var()),
                     "expected_mean": k - 1, "expected_variance": 2 * (k - 1) * (1 - 1 / 60)})
    write(qrow, OUT / "dice.parquet")

    # ---- 5. German tank
    R = 200_000
    m = np.array([rng.choice(1000, 15, replace=False).max() + 1 for _ in range(R)])
    est = m + m / 15 - 1
    log["tank"] = {"mean": float(est.mean()), "standard_error": float(est.std() / math.sqrt(R)), "variance": float(est.var()), "expected_variance": exp["T5"]["variance"]}

    # ---- 6. Marchenko-Pastur
    Z = rng.normal(size=(2000, 500))
    S = Z.T @ Z / 2000
    ev = np.linalg.eigvalsh(S)
    cdf, mass = marchenko_pastur_cdf(np.sort(ev), 0.25)
    emp = np.arange(1, len(ev) + 1) / len(ev)
    ks = float(max(np.abs(emp - cdf).max(), np.abs(emp - 1 / len(ev) - cdf).max()))
    log["marchenko_pastur"] = {"smallest": float(ev.min()), "largest": float(ev.max()), "mean": float(ev.mean()), "mean_square": float((ev ** 2).mean()), "largest_cdf_difference": ks,
                               "density_mass": mass}
    print(f"  dice {[(r['die'], round(r['mean'], 4), round(r['variance'], 4), round(r['expected_variance'], 4)) for r in qrow]}; tank {log['tank']}; MP {log['marchenko_pastur']}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
