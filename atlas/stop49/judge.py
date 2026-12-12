"""Stop 49 judge: every prediction of docs/stop-49-predictions.md against data/oprog/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/oprog")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-49.json"))
    shapes = {s["shape"]: s for s in pq.read_table("data/coxeter/shapes.parquet").to_pylist()}

    k = [r for r in load("klee_minty") if r["rule"] == "dantzig"]
    ok = len(k) == 7 and all(r["pivots"] == exp["O1"][str(r["d"])]["pivots"] and r["distinct_corners_visited"] == exp["O1"][str(r["d"])]["vertices_visited"]
                             and r["optimum"] == str(exp["O1"][str(r["d"])]["optimum"]) and json.loads(r["final_x"]) == ["0"] * (r["d"] - 1) + [str(100 ** (r["d"] - 1))] for r in k)
    judge("O1", ok, f"Dantzig pivots {[r['pivots'] for r in k]}, corners visited {[r['distinct_corners_visited'] for r in k]}, optimum 100^(d-1) at (0, ..., 0, 100^(d-1))", len(k))

    d = {r["shape"]: r for r in load("diameters")}
    sw = [d[s] for s in exp["O2"]["sweep"] if s in d]
    okA = len(sw) == len(exp["O2"]["sweep"]) and all(r["edges"] == r["stop1_edges"] and r["connected"] and r["slack"] >= 0 for r in sw)
    simp = [r for r in sw if r["vertices"] == r["dim"] + 1]
    cube = [r for r in sw if r["vertices"] == 2 ** r["dim"] and r["facets"] == 2 * r["dim"]]
    okB = len(simp) == 6 and len(cube) == 6 and all(r["slack"] == 0 and r["diameter"] == 1 for r in simp) and all(r["slack"] == 0 and r["diameter"] == r["dim"] for r in cube)
    names = {r["name"]: r for r in sw if r["name"]}
    okC = all(names[g]["diameter"] == v for g, v in exp["O2"]["stop44_diameters"].items())
    okD = all(d[s]["diameter"] == v[1] for s, v in exp["O2"]["permutohedra"].items())
    judge("O2", okA and okB and okC and okD, f"{len(sw)} shapes within the Hirsch bound (least slack {min(r['slack'] for r in sw)}, tight on {sum(r['slack'] == 0 for r in sw)}); "
          f"simplices and cubes tight; 23 regular diameters = stop 44's; permutohedra {[d[s]['diameter'] for s in exp['O2']['permutohedra']]}", len(sw) + len(exp["O2"]["permutohedra"]))

    a = load("assignment")
    ok = len(a) == 600 and all(r["lp_is_permutation"] and abs(r["lp_value"] - r["brute_force"]) < 1e-9 and abs(r["hungarian"] - r["brute_force"]) < 1e-9
                               and abs(r["dual_value"] - r["lp_value"]) < 1e-9 for r in a)
    judge("O3", ok, f"600 instances: every LP optimum a permutation matrix (largest distance from 0/1 {max(r['largest_distance_from_0_or_1'] for r in a):.1e}), "
                    f"equal to brute force, Hungarian and the dual (largest dual gap {max(abs(r['dual_value'] - r['lp_value']) for r in a):.1e})", len(a))

    f = load("flows")
    ok = len(f) == len(exp["O4"]["sweep"]) and all(r["edge_flow"] == round(r["degree"]) and abs(r["degree"] - round(r["degree"])) < 1e-12 and r["corner_disjoint_paths"] >= r["dim"] for r in f)
    judge("O4", ok, f"{len(f)} shapes: edge flow = degree; corner-disjoint paths >= d (equal to the degree on {sum(r['corner_disjoint_paths'] == round(r['degree']) for r in f)})", len(f))

    t = load("tours")
    hk = [r for r in t if r["method"] == "Held-Karp"]
    hc = [r for r in t if r["method"] != "Held-Karp"]
    okA = len(hk) == 25 and all(abs(r["tour"] - r["vertices"]) < 1e-9 for r in hk)
    okB = len(hc) == 37 and all(r["found"] and abs(r["tour"] - r["vertices"]) < 1e-9 for r in hc)
    missing = [(r["shape"], r["name"], r["vertices"]) for r in hc if not r["found"]]
    judge("O5", okA and okB, f"Held-Karp: {sum(abs(r['tour'] - r['vertices']) < 1e-9 for r in hk)} of {len(hk)} tours = V; cycles along edges found for {len(hc) - len(missing)} of {len(hc)}"
          + (f"; not found: {missing}" if missing else ""), len(t))

    v = load("vertex_cover")
    ip = [r for r in v if r["ip_value"] is not None]
    plat = {r["name"]: r for r in v if r["name"] in exp["O6"]["platonic_cover"]}
    ok = len(v) == len(exp["O6"]["lp_sweep"]) and all(abs(r["lp_value"] - r["vertices"] / 2) < 1e-9 for r in v) and len(ip) == len(exp["O6"]["ip_sweep"]) \
        and all(r["ip_status"] == 0 and ((r["ip_value"] == r["vertices"] / 2) == r["bipartite"]) and r["ip_value"] >= r["vertices"] / 2 for r in ip) \
        and all(plat[n]["ip_value"] == w for n, w in exp["O6"]["platonic_cover"].items())
    judge("O6", ok, f"LP = V/2 on {len(v)}; integer optimum = V/2 exactly on the {sum(r['bipartite'] for r in ip)} bipartite of {len(ip)}; Platonic {[plat[n]['ip_value'] for n in exp['O6']['platonic_cover']]}", len(v))

    # amendment 1 (docs/stop-49-amendment-1.md): the pruned search on the same 37 shapes
    pr = load("tours_pruned")
    miss = [(r["shape"], r["name"], r["vertices"], r["search_steps"]) for r in pr if not r["found"]]
    ok = len(pr) == 37 and not miss and all(abs(r["tour"] - r["vertices"]) < 1e-9 for r in pr)
    judge("O5b", ok, f"pruned search found cycles for {len(pr) - len(miss)} of {len(pr)}, each tour V long" + (f"; not found: {miss}" if miss else ""), len(pr))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
