"""Stop 54 judge: every prediction of docs/stop-54-predictions.md against data/fourier/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/fourier")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-54.json"))
    log = json.load(open(OUT / "build_log.json"))

    t = load("theta")
    st7 = exp["H1"]["stop7"]
    first = {r["lattice"]: r for r in t if r["t"] == 1.0}
    ok = len(t) == 28 and all(r["relative_difference"] < 1e-12 for r in t) \
        and all(abs(first[k]["gram_det"] - v["det"][0] / v["det"][1]) < 1e-9 and first[k]["minimal_vectors"] == v["kissing"] and first[k]["dual_minimal_vectors"] == v["dual_kissing"] for k, v in st7.items()) \
        and log["e8_shells"] == exp["H1"]["e8_shells"] and all(log["e8_shells"][k] == v for k, v in exp["H1"]["stop7_e8_shells"].items())
    judge("H1", ok, f"Poisson on 14 lattices at t = 1, 1.3: largest difference {max(r['relative_difference'] for r in t):.1e}; dets and minimal vectors = stop 7 (lattice and dual); "
                    f"E8 shells {list(log['e8_shells'].values())}", len(t))

    c = load("gauss_circle")
    ok = log["circle_counts"] == exp["H2"]["N"] and abs(log["circle_rms_slope"] - 0.5) < 0.05
    judge("H2", ok, f"N = {log['circle_counts']}; RMS of the error {[round(r['rms_error'], 2) for r in c]}, slope {log['circle_rms_slope']:.4f}", len(c) + 3)

    p = load("polygon_transforms")
    ok = len(p) == 16 and all(r["largest_difference"] < 1e-10 and abs(r["ft_near_zero"] - r["area"]) < 1e-9 and abs(r["edge_normal_slope"] + 1) < 0.05 and abs(r["generic_slope"] + 2) < 0.05 for r in p)
    judge("H3", ok, f"closed form = quadrature to {max(r['largest_difference'] for r in p):.1e}; slopes along edge normals {min(r['edge_normal_slope'] for r in p):.3f} to {max(r['edge_normal_slope'] for r in p):.3f}, "
                    f"generic {min(r['generic_slope'] for r in p):.3f} to {max(r['generic_slope'] for r in p):.3f}", len(p))

    h = load("hermite")
    ok = len(h) == 11 and all(r["eigen_error"] < 1e-10 and abs(r["dx_dxi"] - exp["H4"]["uncertainty"][str(r["n"])]) < 1e-10 for r in h)
    judge("H4", ok, f"eigen errors up to {max(r['eigen_error'] for r in h):.1e}; dx dxi errors up to {max(abs(r['dx_dxi'] - exp['H4']['uncertainty'][str(r['n'])]) for r in h):.1e}", len(h))

    g = load("gauss_sums")
    ok = len(g) == exp["H5"]["n_max"] and all(r["relative_difference"] < 1e-9 for r in g)
    judge("H5", ok, f"{len(g)} Gauss sums, largest relative difference {max(r['relative_difference'] for r in g):.1e}", len(g))

    d = load("polygon_to_disk")
    ok = abs(log["disk_slope"] + 2) < 0.2
    judge("H6", ok, f"differences from the disk at n = 12, 16, 20, 24: {[f'{r['largest_difference_from_disk']:.2e}' for r in d if r['sides'] in (12, 16, 20, 24)]}, slope {log['disk_slope']:.4f}", len(d))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
