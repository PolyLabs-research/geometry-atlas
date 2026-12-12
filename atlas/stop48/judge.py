"""Stop 48 judge: every prediction of docs/stop-48-predictions.md against data/elasticity/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/elasticity")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-48.json"))
    log = json.load(open(OUT / "build_log.json"))

    f = {r["shape"]: r for r in load("frames")}
    e = exp["E1"]
    clean = lambda r: r["edges"] == r["stop1_edges"] and r["in_gap"] == 0
    a = [f[k] for k in e["three_d_mechanisms"] if k in f]
    b = [f[k] for k in e["simplicial_stresses"] if k in f]
    c = [f[k] for k in e["simple_mechanisms"] if k in f]
    ok = len(a) == 16 and all(clean(r) and r["self_stresses"] == 0 and r["mechanisms"] == e["three_d_mechanisms"][r["shape"]] for r in a) \
        and len(b) == 14 and all(clean(r) and r["mechanisms"] == 0 and r["self_stresses"] == e["simplicial_stresses"][r["shape"]]["stresses"] for r in b) \
        and len(c) == 41 and all(clean(r) and r["self_stresses"] == 0 and r["mechanisms"] == e["simple_mechanisms"][r["shape"]] for r in c)
    gap = min(r["smallest_kept"] for r in a + b + c), max(r["largest_dropped"] for r in a + b + c)
    judge("E1", ok, f"16 solids, 14 simplicial (600-cell {f['4d-0020']['self_stresses']} stresses), 41 simple shapes as predicted; "
                    f"kept singular values >= {gap[0]:.1e}, dropped <= {gap[1]:.1e} of the largest", len(a) + len(b) + len(c))

    br = load("breathing")
    sp = load("spring_spectra")
    e = exp["E2"]
    okA = len(br) == 39 and all(abs(r["breathing_omega2"] - e["breathing"][r["shape"]]["omega2"]) < 1e-9 and r["residual"] < 1e-9
                                and abs(r["sum_of_omega2"] - r["two_E"]) < 1e-9 * r["two_E"] for r in br)
    spec = lambda sid: sorted((round(x["omega2"], 6), x["multiplicity"]) for x in sp if x["shape"] == sid)
    raw = lambda sid: [x for x in sp if x["shape"] == sid]
    simplices = {r["dim"]: r["shape"] for r in br if r["vertices"] == r["dim"] + 1}
    cubes = {r["dim"]: r["shape"] for r in br if r["vertices"] == 2 ** r["dim"]}
    okB, okC, n = True, True, 0
    for d in range(2, 9):
        want = {}
        for v, m in e["simplex_spectra"][str(d)].values():
            if m:
                want[v] = want.get(v, 0) + m
        got = raw(simplices[d])
        okB &= len(got) == len(want) and all(any(abs(g["omega2"] - v) < 1e-9 and g["multiplicity"] == m for g in got) for v, m in want.items())
        got = raw(cubes[d])
        want = {v: m for v, m in e["cube_spectra"][str(d)].values()}
        okC &= len(got) == 2 and all(any(abs(g["omega2"] - v) < 1e-9 and g["multiplicity"] == m for g in got) for v, m in want.items())
        n += 2
    judge("E2", okA and okB and okC, f"breathing modes of {len(br)} regular shapes (largest residual {max(r['residual'] for r in br):.1e}); simplex spectra "
                                     f"(e.g. 8-simplex {spec(simplices[8])}); cube spectra all 2 and 0", len(br) + n)

    lr = {r["lattice"]: r for r in load("lattice_elasticity")}
    e = exp["E3"]
    okA = all(lr[k]["anisotropy"] < 1e-12 and abs(lr[k]["mu_fit"] - v) < 1e-12 * v for k, v in e["isotropic_lame"].items())
    okB = all(lr[k]["anisotropy"] > 1e-3 for k in e["anisotropic"])
    cub = {"A3": e["cubic_C11_C12_C44"]["A3 (fcc)"], "A3*": e["cubic_C11_C12_C44"]["A3* (bcc)"], "B3": e["cubic_C11_C12_C44"]["B3 (Z^3 scaled)"]}
    okC = all(abs(lr[k][c] - v) < 1e-12 for k, w in cub.items() for c, v in zip(("C11", "C12", "C44"), w))
    okS = all(r["shell_size"] == r["stop7_kissing"] for r in lr.values())
    okD = all((r["stop43_strength"] >= 4) == (r["anisotropy"] < 1e-12) for r in lr.values() if r["stop43_strength"] is not None)
    judge("E3", okA and okB and okC and okS and okD, "isotropic " + ", ".join(f"{k} {lr[k]['mu_fit']:.6f}" for k in e["isotropic_lame"]) + "; least anisotropy of the rest "
          f"{min(lr[k]['anisotropy'] for k in e['anisotropic']):.4f}; cubic " + ", ".join(f"{k} ({lr[k]['C11']:.4f}, {lr[k]['C12']:.4f}, {lr[k]['C44']:.4f})" for k in cub)
          + "; shells = kissing numbers; stop 43 strengths agree", len(lr))

    bk = [r for r in load("buckling") if r["elements"] == 200]
    ok = len(bk) == 6 and all(abs(r["load"] - exp["E4"][r["case"]]) < 1e-6 * exp["E4"][r["case"]] for r in bk)
    judge("E4", ok, "; ".join(f"{r['case']} {r['load']:.8f} ({(r['load'] - exp['E4'][r['case']]) / exp['E4'][r['case']]:+.1e})" for r in bk), len(bk))

    el = load("elastica")
    e = exp["E5"]
    ok = len(el) == 6 and all(abs(r["load_over_euler"] - e["elastica"][str(r["alpha_degrees"])]["load_over_euler"]) < 1e-8 * r["load_over_euler"]
                              and abs(r["chord"] - e["elastica"][str(r["alpha_degrees"])]["chord"]) < 1e-8 for r in el)
    r90 = next(r for r in el if r["alpha_degrees"] == 90)
    ok = ok and abs(log["ends_touch_alpha_degrees"] - e["ends_touch"]["alpha_degrees"]) < 1e-6 and abs(log["ends_touch_load_over_euler"] - e["ends_touch"]["load_over_euler"]) < 1e-6 \
        and abs(r90["load_over_euler"] - e["rectangular_from_stop31_agm"]) < 1e-8 * r90["load_over_euler"]
    judge("E5", ok, f"largest load error {max(abs(r['load_over_euler'] - r['legendre_load_over_euler']) / r['load_over_euler'] for r in el):.1e}, chord {max(abs(r['chord'] - r['legendre_chord']) for r in el):.1e}; "
                    f"ends touch at {log['ends_touch_alpha_degrees']:.9f} deg, load {log['ends_touch_load_over_euler']:.9f}; 90 deg {r90['load_over_euler']:.10f} vs AGM {e['rectangular_from_stop31_agm']:.10f}", len(el) + 2)

    k = load("kirsch_hole")
    top, bottom = k[-1], k[0]
    ok = abs(top["hoop_at_hole"] - 3.0) < 0.03 and abs(bottom["hoop_at_hole"] + 1.0) < 0.01
    judge("E6", ok, f"hoop stress at the hole: {top['hoop_at_hole']:.5f} at {top['theta_degrees']:.3f} deg (3 +- 0.03), {bottom['hoop_at_hole']:.5f} at {bottom['theta_degrees']:.3f} deg (-1 +- 0.01)", 2)

    # amendment 1 (docs/stop-48-amendment-1.md): the same solution read from the displacements on the hole
    nodes = load("kirsch_hole_nodes")
    top, bottom = nodes[-1], nodes[0]
    ok = abs(top["theta_degrees"] - 90) < 1e-9 and abs(bottom["theta_degrees"]) < 1e-9 and abs(top["hoop_from_displacement"] - 3.0) < 0.03 and abs(bottom["hoop_from_displacement"] + 1.0) < 0.01
    judge("E6b", ok, f"from the displacements on the hole: {top['hoop_from_displacement']:.5f} at 90 deg, {bottom['hoop_from_displacement']:.5f} at 0 deg "
                     f"(exact ring {top['exact_ring']:.5f}, {bottom['exact_ring']:.5f})", 2)

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
