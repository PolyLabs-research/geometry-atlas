"""Stop 53 build: approximations and expansions. Writes data/approx/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import minimize_scalar
from scipy.special import sici

from atlas.approx import (decode_A, decode_bcc, decode_D, decode_E8, decode_Z, fejer_square_wave, monte_carlo_G, pade_exp, polar_vertices, polytope_G,
                          remez, square_wave_sum)

OUT = Path("data/approx")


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
    exp = json.load(open("data/expected/stop-53.json"))

    # ---- 1. Chebyshev by Remez
    g = np.linspace(-1, 1, 20001)
    crow = []
    for n in range(1, 13):
        start = np.cos(np.pi * (np.arange(n + 1) + 0.3) / (n + 1.3))[::-1]          # not the answer: shifted Chebyshev-like points
        E, top, ext, c, it = remez(lambda x, n=n: x ** n, n - 1, -1, 1, g, np.sort(start))
        target = np.sort(np.cos(np.pi * np.arange(n + 1) / n))
        crow.append({"n": n, "levelled_error": E, "largest_error": top, "iterations": it, "extremes": json.dumps(list(map(float, np.sort(ext)))),
                     "largest_extreme_offset": float(np.abs(np.sort(ext) - target).max())})
    write(crow, OUT / "chebyshev_remez.parquet")
    print(f"  Remez x^n: {[(r['n'], f'{r['levelled_error']:.6e}', r['iterations']) for r in crow][:5]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. |x| (through sqrt t on [0, 1])
    s = np.linspace(0, 1, 200001)
    tg = s ** 2
    brow = []
    for n in range(2, 65, 2):
        m = n // 2
        start = np.sort((1 + np.cos(np.pi * np.arange(m + 2) / (m + 1))) / 2)        # Chebyshev points in t = x^2 (first try, clustered as t^2, was singular at m = 31)
        E, top, ext, c, it = remez(np.sqrt, m, 0.0, 1.0, tg, start)
        brow.append({"n": n, "E_n": E, "largest_error": top, "n_E_n": n * E, "iterations": it})
    write(brow, OUT / "bernstein.parquet")
    print(f"  |x|: n E_n at 2, 16, 64: {brow[0]['n_E_n']:.10f}, {brow[7]['n_E_n']:.8f}, {brow[-1]['n_E_n']:.8f} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Gibbs
    K = exp["A3"]["K"]
    xs = np.linspace(1e-6, 3 * np.pi / (2 * K + 2), 4001)
    S = square_wave_sum(xs, K)
    i = int(np.argmax(S))
    r = minimize_scalar(lambda x: -square_wave_sum(np.array([x]), K)[0], bounds=(xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]), method="bounded", options={"xatol": 1e-14})
    log["gibbs_peak"], log["gibbs_peak_at"] = float(-r.fun), float(r.x)
    log["gibbs_limit"] = float(2 / np.pi * sici(np.pi)[0])
    xf = np.linspace(1e-6, np.pi - 1e-6, 200001)
    log["fejer_max"] = float(fejer_square_wave(xf, 2 * K + 1).max())
    grow = []
    for K2 in (5, 10, 20, 50, 100, 200, 500, 1000):
        xs = np.linspace(1e-6, 3 * np.pi / (2 * K2 + 2), 4001)
        S = square_wave_sum(xs, K2)
        grow.append({"K": K2, "peak": float(S.max()), "minus_limit": float(S.max() - log["gibbs_limit"])})
    write(grow, OUT / "gibbs.parquet")
    print(f"  Gibbs peak {log['gibbs_peak']:.10f} vs {log['gibbs_limit']:.10f}; Fejer max {log['fejer_max']:.6f} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. lattice quantizers
    cells = {"Z2 (square)": coordinates("2d-0002", 2), "A2 (hexagon)": coordinates("2d-0004", 2), "Z3 (cube)": coordinates("3d-0003", 3),
             "A3 (rhombic dodecahedron)": polar_vertices(coordinates("3d-0005", 3)), "A3* (truncated octahedron)": coordinates("3d-0009", 3),
             "Z4 (tesseract)": coordinates("4d-0004", 4), "D4 (24-cell)": coordinates("4d-0007", 4)}
    b1, b2 = np.array([1.0, -1.0, 0.0]), np.array([0.0, 1.0, -1.0])
    mc = {"Z2 (square)": (lambda m, r: r.random((m, 2)), decode_Z, 2, 1.0), "A2 (hexagon)": (lambda m, r: r.random((m, 1)) * b1 + r.random((m, 1)) * b2, decode_A, 2, math.sqrt(3)),
          "Z3 (cube)": (lambda m, r: r.random((m, 3)), decode_Z, 3, 1.0), "A3 (rhombic dodecahedron)": (lambda m, r: 2 * r.random((m, 3)), decode_D, 3, 2.0),
          "A3* (truncated octahedron)": (lambda m, r: r.random((m, 3)), decode_bcc, 3, 0.5), "Z4 (tesseract)": (lambda m, r: r.random((m, 4)), decode_Z, 4, 1.0),
          "D4 (24-cell)": (lambda m, r: 2 * r.random((m, 4)), decode_D, 4, 2.0), "E8": (lambda m, r: 2 * r.random((m, 8)), decode_E8, 8, 1.0)}
    rng = np.random.default_rng(53)
    qrow = []
    for name in exp["A4"]["G"]:
        Gx, vol = polytope_G(cells[name]) if name in cells else (None, None)
        sampler, dec, n, V = mc[name]
        Gm, se, rmax = monte_carlo_G(sampler, dec, n, V, 4_000_000, rng)
        qrow.append({"lattice": name, "dim": n, "G_exact_from_cell": Gx, "G_monte_carlo": Gm, "standard_error": se, "largest_error_length": rmax,
                     "expected": exp["A4"]["G"][name]})
        print(f"    {name}: exact {Gx}, MC {Gm:.7f} +- {se:.1e} [{time.time() - t0:.0f}s]", flush=True)
    write(qrow, OUT / "quantizers.parquet")

    # ---- 5. Pade
    prow = []
    for m in range(7):
        for n in range(7):
            p, q, lead = pade_exp(m, n)
            prow.append({"m": m, "n": n, "numerator": json.dumps([str(v) for v in p]), "denominator": json.dumps([str(v) for v in q]), "leading_error": str(lead),
                         "error_at_1": float(math.e - sum(float(v) for v in p) / sum(float(v) for v in q)) if sum(q) != 0 else None})
    write(prow, OUT / "pade.parquet")

    # ---- 6. polygons
    arow = []
    for sid in ("2d-0004", "2d-0005", "2d-0006", "2d-0007", "2d-0008", "2d-0009", "2d-0010", "2d-0011", "2d-0012", "2d-0013", "2d-0014", "2d-0015", "2d-0016"):
        X = coordinates(sid, 2)
        X = X - X.mean(axis=0)
        n = len(X)
        X = X[np.argsort(np.arctan2(X[:, 1], X[:, 0]))]
        nxt = np.roll(X, -1, axis=0)
        edge = float(np.linalg.norm(nxt - X, axis=1).mean())
        R = float(np.linalg.norm(X, axis=1).mean())
        r = float(np.linalg.norm((X + nxt) / 2, axis=1).mean())
        arow.append({"n": n, "source": sid, "p": n * edge / (2 * R), "q": n * edge / (2 * r)})
    for n in (48, 96):
        arow.append({"n": n, "source": "formula", "p": n * math.sin(math.pi / n), "q": n * math.tan(math.pi / n)})
    for a in arow:
        a["huygens_minus_pi"] = (2 * a["p"] + a["q"]) / 3 - math.pi
        a["ratio_to_leading"] = a["huygens_minus_pi"] / (math.pi ** 5 / (20 * a["n"] ** 4))
    write(arow, OUT / "polygons.parquet")

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
