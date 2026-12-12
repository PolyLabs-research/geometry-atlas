"""Stop 55 judge: every prediction of docs/stop-55-predictions.md against data/transforms/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/transforms")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-55.json"))
    log = json.load(open(OUT / "build_log.json"))

    r, f = load("radon_polygons"), load("back_projection")
    okA = len(r) == 16 and all(x["largest_integral_error"] < 1e-12 for x in r)
    okB = all(abs(x["mean_width"] - x["expected_mean_width"]) < 1e-4 for x in r)
    okC = len(f) == 3 and all(x["largest_inside_error"] < 0.05 and x["largest_outside_error"] < 0.05 for x in f)
    judge("T1", okA and okB and okC, f"integrals = areas to {max(x['largest_integral_error'] for x in r):.1e}; mean widths to {max(abs(x['mean_width'] - x['expected_mean_width']) for x in r):.1e}; "
                                     f"back-projection inside {[round(x['largest_inside_error'], 4) for x in f]}, outside {[round(x['largest_outside_error'], 4) for x in f]}", len(r) + len(f))

    a = load("abel")
    ok = len(a) == 4 and all(x["largest_error"] < 1e-10 for x in a[:3]) and a[3]["largest_error"] < 1e-8
    judge("T2", ok, ", ".join(f"{x['function']} {x['largest_error']:.1e}" for x in a), len(a))

    t = load("talbot")
    ok = len(t) == 20 and all(x["relative_error"] < 1e-7 for x in t)
    judge("T3", ok, f"20 inversions, largest relative error {max(x['relative_error'] for x in t):.1e}", len(t))

    m = load("mellin_zeta")
    ok = len(m) == 10 and all(abs(x["computed"] - x["expected"]) < (1e-12 if x["quantity"].startswith("Gamma") else 1e-10) for x in m)
    judge("T4", ok, ", ".join(f"{x['quantity']} {abs(x['computed'] - x['expected']):.1e}" for x in m), len(m))

    h = load("hilbert")
    ok = log["periodic_hilbert_error"] < 1e-12 and all(x["error"] < (1e-8 if x["case"] == "Lorentzian" else 1e-6) for x in h)
    judge("T5", ok, f"periodic {log['periodic_hilbert_error']:.1e}; " + ", ".join(f"{x['case'][0]} {x['at']}: {x['error']:.1e}" for x in h), len(h) + 1)

    s = load("shadows")
    ok = len(s) == 16 and all(x["largest_shadow_formula_difference"] < 1e-12 and abs(x["mean_shadow"] - x["expected_mean"]) < 4 * x["standard_error"]
                              and abs(x["surface_from_hull"] - x["surface_from_stop1"]) < 1e-9 for x in s)
    judge("T6", ok, f"hull shadow = face formula to {max(x['largest_shadow_formula_difference'] for x in s):.1e}; mean shadows within "
                    f"{max(abs(x['mean_shadow'] - x['expected_mean']) / x['standard_error'] for x in s):.2f} standard errors of S/4", len(s))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
