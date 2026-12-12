"""Stop 55 build: integral transforms, operational calculus. Writes data/transforms/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.signal import hilbert
from scipy.special import erfc

from atlas.transforms import (abel_forward, abel_inverse_disk, chords, fbp, inside_and_distance, mellin_gamma, ordered, principal_value,
                              radon_integral_and_width, shadow_areas, talbot, zeta_from_theta)
from atlas.oprog import edge_graph

OUT = Path("data/transforms")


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
    exp = json.load(open("data/expected/stop-55.json"))

    # ---- 1. Radon of polygons
    rrow, frow = [], []
    for sid, v in exp["T1"]["polygons"].items():
        V = ordered(coordinates(sid, 2))
        V = V / np.linalg.norm(V, axis=1).mean()
        ints, widths = zip(*[radon_integral_and_width(V, k * 2 * math.pi / 360) for k in range(360)])
        rrow.append({"shape": sid, "sides": v["n"], "largest_integral_error": float(max(abs(x - v["area"]) for x in ints)), "mean_width": float(np.mean(widths)),
                     "expected_mean_width": v["mean_width"]})
        if sid in exp["T1"]["fbp"]:
            X, Y, f = fbp(V)
            inside, dist = inside_and_distance(V, X, Y)
            far = dist > 0.05
            frow.append({"shape": sid, "sides": v["n"], "largest_inside_error": float(np.abs(f[far & inside] - 1).max()), "largest_outside_error": float(np.abs(f[far & ~inside]).max()),
                         "pixels_checked": int(far.sum()), "reconstructed_area": float(f.sum() * (X[0, 1] - X[0, 0]) ** 2)})
            print(f"    FBP {sid}: inside {frow[-1]['largest_inside_error']:.4f}, outside {frow[-1]['largest_outside_error']:.4f} [{time.time() - t0:.0f}s]", flush=True)
    write(rrow, OUT / "radon_polygons.parquet")
    write(frow, OUT / "back_projection.parquet")

    # ---- 2. Abel
    arow = []
    ss = np.linspace(0.0, 0.98, 50)
    for name, f, R, want in (("disk", lambda r: 1.0, 1.0, lambda s: 2 * math.sqrt(1 - s * s)), ("gaussian", lambda r: math.exp(-r * r), np.inf, lambda s: math.sqrt(math.pi) * math.exp(-s * s)),
                             ("half sphere", lambda r: math.sqrt(max(1 - r * r, 0.0)), 1.0, lambda s: math.pi / 2 * (1 - s * s))):
        errs = [abs(abel_forward(f, s, R) - want(s)) for s in ss]
        arow.append({"function": name, "points": len(ss), "largest_error": float(max(errs))})
    inv = [abs(abel_inverse_disk(r) - 1) for r in np.linspace(0.0, 0.95, 20)]
    arow.append({"function": "inverse of 2 sqrt(1 - s^2)", "points": 20, "largest_error": float(max(inv))})
    write(arow, OUT / "abel.parquet")

    # ---- 3. Talbot
    trow = []
    pairs = [("1/(s+1)", lambda s: 1 / (s + 1), lambda t: math.exp(-t)), ("1/(s^2+1)", lambda s: 1 / (s * s + 1), math.sin),
             ("1/sqrt(s)", lambda s: 1 / np.sqrt(s), lambda t: 1 / math.sqrt(math.pi * t)), ("1/(s(s+1))", lambda s: 1 / (s * (s + 1)), lambda t: 1 - math.exp(-t)),
             ("exp(-sqrt s)/s", lambda s: np.exp(-np.sqrt(s)) / s, lambda t: float(erfc(1 / (2 * math.sqrt(t)))))]
    for name, F, f in pairs:
        for t in exp["T3"]["t"]:
            got = talbot(F, t, exp["T3"]["M"])
            trow.append({"transform": name, "t": t, "talbot": float(got), "exact": f(t), "relative_error": abs(got - f(t)) / abs(f(t))})
    write(trow, OUT / "talbot.parquet")

    # ---- 4. Mellin and zeta
    mrow = [{"quantity": f"Gamma({s})", "computed": mellin_gamma(float(s)), "expected": v} for s, v in exp["T4"]["gamma"].items()]
    mrow += [{"quantity": f"zeta({s})", "computed": zeta_from_theta(float(s)), "expected": v} for s, v in exp["T4"]["zeta"].items()]
    write(mrow, OUT / "mellin_zeta.parquet")
    print(f"  zeta {[(r['quantity'], round(r['computed'], 12)) for r in mrow[4:]]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Hilbert and Kramers-Kronig
    x = 2 * np.pi * np.arange(1024) / 1024
    log["periodic_hilbert_error"] = float(np.abs(np.imag(hilbert(np.cos(5 * x))) - np.sin(5 * x)).max())
    hrow = []
    lor = lambda y: 1 / (1 + y * y)
    for x0 in exp["T5"]["lorentz_points"]:
        H = -principal_value(lor, x0) / math.pi
        hrow.append({"case": "Lorentzian", "at": x0, "computed": H, "expected": x0 / (1 + x0 * x0), "error": abs(H - x0 / (1 + x0 * x0))})
    g = exp["T5"]["oscillator"]["gamma"]
    chi = lambda w: 1 / (1 - w * w - 1j * g * w)
    for w in exp["T5"]["oscillator"]["points"]:
        kk = principal_value(lambda y: chi(y).imag, w) / math.pi
        hrow.append({"case": "Kramers-Kronig", "at": w, "computed": kk, "expected": chi(w).real, "error": abs(kk - chi(w).real)})
    write(hrow, OUT / "hilbert.parquet")

    # ---- 6. shadows
    rng = np.random.default_rng(55)
    srow = []
    for sid, v in exp["T6"]["solids"].items():
        X = coordinates(sid, 3)
        _, m = edge_graph(X)
        X = (X - X.mean(axis=0)) / m
        U = rng.standard_normal((20000, 3))
        U /= np.linalg.norm(U, axis=1)[:, None]
        sh, fm, S = shadow_areas(X, U)
        srow.append({"shape": sid, "name": v["name"], "surface_from_hull": S, "surface_from_stop1": v["surface"], "largest_shadow_formula_difference": float(np.abs(sh - fm).max()),
                     "mean_shadow": float(sh.mean()), "standard_error": float(sh.std(ddof=1) / math.sqrt(len(sh))), "expected_mean": v["mean_shadow"]})
        print(f"    {v['name']}: mean shadow {srow[-1]['mean_shadow']:.5f} +- {srow[-1]['standard_error']:.1e} vs {v['mean_shadow']:.5f} [{time.time() - t0:.0f}s]", flush=True)
    write(srow, OUT / "shadows.parquet")

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
