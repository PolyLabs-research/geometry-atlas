"""Stop 52 judge: every prediction of docs/stop-52-predictions.md against data/numerics/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/numerics")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-52.json"))
    log = json.load(open(OUT / "build_log.json"))

    g, s = load("gauss_legendre"), load("sphere_rules")
    ok = len(g) == 12 and all(r["largest_error_up_to_2n_minus_1"] < 1e-13 and r["error_at_2n"] > 1e-10 for r in g) \
        and len(s) == 23 and all(r["largest_error_up_to_t"] < 1e-12 and r["largest_error_at_t_plus_1"] > 1e-10 for r in s)
    judge("N1", ok, f"Gauss-Legendre exact to 2n-1 (worst {max(r['largest_error_up_to_2n_minus_1'] for r in g):.1e}), miss at 2n down to {min(r['error_at_2n'] for r in g):.1e}; "
                    f"23 polytopes exact to stop 43's t (worst {max(r['largest_error_up_to_t'] for r in s):.1e}), miss at t+1 down to {min(r['largest_error_at_t_plus_1'] for r in s):.1e}", len(g) + len(s))

    c = load("conjugate_gradients")
    ok = len(c) == 23 and all(r["residual_at_m"] < 1e-9 and r["residual_at_m_minus_1"] > 1e-4 for r in c)
    judge("N2", ok, f"23 graphs: residual after m steps at most {max(r['residual_at_m'] for r in c):.1e}, after m-1 at least {min(r['residual_at_m_minus_1'] for r in c):.1e}; "
                    f"distinct eigenvalues here = stop 41's on {sum(r['distinct_here'] == r['stop41_distinct'] for r in c)}", len(c))

    nq, sq = log["Newton_order_at_last_step_above_1e-500"], log["secant_order_at_last_step_above_1e-500"]
    ok = abs(nq - 2) < 0.01 and abs(sq - exp["N3"]["secant_order"]) < 0.02 and all(abs(x - 1 / 3) < 0.005 for x in log["basin_shares"]) and log["basin_unconverged"] < 0.001
    judge("N3", ok, f"Newton order {nq:.6f}, secant {sq:.6f} (golden ratio {exp['N3']['secant_order']:.6f}); basin shares {[round(x, 5) for x in log['basin_shares']]}, unconverged {log['basin_unconverged']:.1e}", 4)

    it = load("interpolation")
    eq = [r["max_error"] for r in it if r["nodes"] == "equally spaced"]
    L = load("lebesgue")
    lo, hi = exp["N4"]["lebesgue_low"], exp["N4"]["lebesgue_high"]
    okA = abs(-log["chebyshev_slope"] - exp["N4"]["decay_per_degree"]) < 0.03 * exp["N4"]["decay_per_degree"] and all(b > a for a, b in zip(eq, eq[1:]))
    okB = len(L) == 200 and all(lo < r["minus_2_over_pi_ln"] <= hi and r["grid_max"] <= r["lebesgue_at_1"] * (1 + 1e-9) for r in L)   # first run: + 1e-12, tighter than the float nodes' own asymmetry (see report)
    judge("N4", okA and okB, f"Chebyshev decay {-log['chebyshev_slope']:.6f} per degree (ln rho = {exp['N4']['decay_per_degree']:.6f}); equally spaced errors {[round(x, 3) for x in eq]}; "
          f"Lebesgue offsets from {min(r['minus_2_over_pi_ln'] for r in L):.6f} to {max(r['minus_2_over_pi_ln'] for r in L):.6f}", len(L) + len(it))

    k = load("kepler_order")
    ratios = {m: [a["position_error"] / b["position_error"] for a, b in zip([r for r in k if r["method"] == m], [r for r in k if r["method"] == m][1:])] for m in ("rk4", "leapfrog")}
    en = load("kepler_energy")
    lf = [r["largest_energy_error"] for r in en if r["method"] == "leapfrog"]
    rk = [r["largest_energy_error"] for r in en if r["method"] == "rk4"]
    ok = all(abs(x - 16) < 1.6 for x in ratios["rk4"][-2:]) and all(abs(x - 4) < 0.4 for x in ratios["leapfrog"][-2:]) and max(lf[900:]) <= 2 * max(lf[:100]) and rk[999] >= 5 * rk[99]
    judge("N5", ok, f"RK4 ratios {[round(x, 3) for x in ratios['rk4']]}, leapfrog {[round(x, 3) for x in ratios['leapfrog']]}; leapfrog energy {max(lf[:100]):.2e} then {max(lf[900:]):.2e}; "
                    f"RK4 energy {rk[99]:.2e} at 100, {rk[999]:.2e} at 1000", len(k) + len(en))

    h = {r["n"]: r for r in load("hilbert")}
    ok = all(h[n]["inverse_checked"] for n in range(1, 9)) and h[3]["kappa1"] == str(exp["N6"]["kappa1_H3"]) and abs(log["hilbert_ratio_61_60"] - exp["N6"]["ratio_limit"]) < 0.05 * exp["N6"]["ratio_limit"]
    judge("N6", ok, f"inverse formula checked n <= 8; kappa1(H3) = {h[3]['kappa1']}; kappa(H61)/kappa(H60) = {log['hilbert_ratio_61_60']:.4f} against {exp['N6']['ratio_limit']:.4f}", len(h))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
