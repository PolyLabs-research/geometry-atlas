"""Stop 47 judge: every prediction of docs/stop-47-predictions.md against data/thermo/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/thermo")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-47.json"))
    log = json.load(open(OUT / "build_log.json"))

    c = {r["cycle"].split()[0].lower(): r for r in load("cycles")}
    p = load("ts_polygons")
    e = exp["H1"]
    best = max(r["efficiency"] for r in p)
    ok = len(c) == 3 and all(abs(c[k]["efficiency"] - e[k]) < 1e-8 for k in ("carnot", "otto", "diesel")) and len(p) == 10_000 and best <= 0.7 \
        and abs(log["rectangle_efficiency"] - 0.7) < 1e-12
    judge("H1", ok, f"Carnot {c['carnot']['efficiency']:.10f}, Otto {c['otto']['efficiency']:.10f}, Diesel {c['diesel']['efficiency']:.10f}; "
                    f"best of {len(p)} T-S polygons {best:.6f}; rectangle {log['rectangle_efficiency']:.15f}", len(c) + len(p) + 1)

    r = load("surface_heat_rates")
    s34 = exp["H2"]["stop34_first_note"]
    ok = len(r) == 5 and all(abs(x["relative_to_mesh_note"]) < 1e-4 and abs(x["measured_rate"] - s34[x["solid"]]) / s34[x["solid"]] < 0.01 for x in r)
    judge("H2", ok, "; ".join(f"{x['solid']} rate {x['measured_rate']:.6f}, {x['relative_to_mesh_note']:+.1e} to mesh, {x['relative_to_stop34']:+.1e} to stop 34" for x in r), len(r))

    f = [x for x in load("stefan_front") if x["t"] in (0.25, 0.5, 1.0)]
    lam = exp["H3"]["lambda"]
    ok = len(f) == 3 and abs(log["neumann_lambda"] - lam) < 1e-9 and all(abs(x["front_enthalpy"] - 2 * lam * math.sqrt(x["t"])) / (2 * lam * math.sqrt(x["t"])) < 0.01 for x in f)
    judge("H3", ok, f"lambda {log['neumann_lambda']:.9f}; " + ", ".join(f"t = {x['t']}: front {x['front_enthalpy']:.6f} vs {x['front_neumann']:.6f} ({x['relative_error']:+.1e})" for x in f), len(f))

    v = load("view_factors")
    e = exp["H4"]
    cube = [x for x in v if x["solid"] == "cube"]
    tet = [x for x in v if x["solid"] == "tetrahedron"]
    want = lambda x: e["tetrahedron"] if x["solid"] == "tetrahedron" else (e["cube_opposite"] if x["angle_between_normals"] > 179 else e["cube_adjacent"])
    z = [abs(x["view_factor"] - want(x)) / x["standard_error"] for x in cube + tet]
    ok = len(cube) == 30 and len(tet) == 12 and sum(x["angle_between_normals"] > 179 for x in cube) == 6 and max(z) < 4 \
        and abs(log["hottel_unit_squares_at_1"] - e["cube_opposite"]) < 1e-12
    judge("H4", ok, f"Hottel {log['hottel_unit_squares_at_1']:.6f}; 30 cube and 12 tetrahedron face pairs, largest distance {max(z):.2f} standard errors", len(cube) + len(tet))

    cr = load("vdw_critical")
    red = cr[0]
    m9 = next(x for x in load("vdw_coexistence") if x["T"] == 0.9)
    ok = (red["a"], red["b"], red["R"]) == (3.0, 1 / 3, 8 / 3) and max(abs(red[k] - 1) for k in ("p_c", "V_c", "T_c")) < 1e-10 \
        and all(abs(x["Z_c"] - exp["H5"]["critical_compressibility"]) < 1e-10 for x in cr) and abs(m9["p_saturation"] - exp["H5"]["saturation_pressure_at_0_9_recalled"]) < 1e-3
    judge("H5", ok, f"reduced critical point ({red['p_c']:.13f}, {red['V_c']:.13f}, {red['T_c']:.13f}); Z_c within {max(abs(x['Z_c'] - 0.375) for x in cr):.1e} of 3/8 "
                    f"for {len(cr)} gases; T = 0.9: p_sat {m9['p_saturation']:.6f}", len(cr) + 1)

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
