"""Stop 1 judge: compare the built tables with data/expected/stop-01.json.

  uv run python -m atlas.stop01.judge
"""
import json
from collections import Counter, defaultdict
from math import factorial
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/coxeter")
exp = json.loads(Path("data/expected/stop-01.json").read_text())
G = pq.read_table(OUT / "groups.parquet").to_pylist()
C = pq.read_table(OUT / "constructions.parquet").to_pylist()
S = pq.read_table(OUT / "shapes.parquet").to_pylist()
K = pq.read_table(OUT / "geomcheck.parquet").to_pylist()
verdicts = []


def judge(pid, ok, detail):
    verdicts.append({"prediction": pid, "held": bool(ok), "detail": detail})
    print(f"{pid:3s} {'HELD  ' if ok else 'FAILED'} {detail}")


def per_rank(kind):
    c = Counter(g["rank"] for g in G if g["kind"] == kind and g["in_tested_range"])
    return c


fin = [g for g in G if g["kind"] == "finite" and g["in_tested_range"]]
fr = per_rank("finite")
names = defaultdict(list)
for g in fin:
    names[g["rank"]].append(g["group"])
ok = all(fr[int(r)] == n for r, n in exp["finite_per_rank"].items()) and \
    all(sorted(names[int(r)]) == sorted(v) for r, v in exp["finite_names"].items())
trees = all(len(json.loads(g["edges"])) == g["rank"] - 1 and max(e[2] for e in json.loads(g["edges"])) <= 5
            for g in fin if g["rank"] >= 3)
judge("G1", ok and trees, f"finite per rank {dict(sorted(fr.items()))}; all rank>=3 are trees with labels <= 5: {trees}")
ar = per_rank("flat")
judge("G2", all(ar[int(r)] == n for r, n in exp["affine_per_rank"].items()), f"flat per rank {dict(sorted(ar.items()))}")
lr = per_rank("hyperbolic compact")
judge("G3", all(lr[int(r)] == n for r, n in exp["lanner_per_rank"].items()), f"compact hyperbolic per rank {dict(sorted(lr.items()))}")


def formula(name):
    if name.startswith("I2("):
        p = int(name[3:-1])
        return 2 * p, [2, p]
    fam, n = name[0], int(name[1:])
    if fam == "A":
        return factorial(n + 1), list(range(2, n + 2))
    if fam == "B":
        return 2 ** n * factorial(n), list(range(2, 2 * n + 1, 2))
    if fam == "D":
        return 2 ** (n - 1) * factorial(n), sorted(list(range(2, 2 * n - 1, 2)) + [n])
    return exp["orders"][name], exp["degrees"][name]


allfin = [g for g in G if g["kind"] == "finite"]
bad_o = [g["group"] for g in allfin if not (g["order"] == g["order_from_degrees"] == formula(g["group"])[0]
                                              and g["order_direct"] in (None, g["order"]))]
n_direct = sum(1 for g in allfin if g["order_direct"] is not None)
judge("G4", not bad_o, f"{len(allfin)} finite groups: route 1 = route 2 = formula for all; direct count agrees for the {n_direct} done; mismatches {bad_o}")
bad_d = [g["group"] for g in allfin if g["degrees"] != formula(g["group"])[1] or g["reflections"] != sum(d - 1 for d in g["degrees"])]
bad_r = [k for k, v in exp["reflections"].items() if next(g for g in allfin if g["group"] == k)["reflections"] != v]
judge("G5", not bad_d and not bad_r, f"degrees and reflection counts: mismatches {bad_d + bad_r}")

n38 = sum(1 for c in C if c["dim"] >= 3)
judge("W1", n38 == exp["constructions_rank_3_to_8"], f"{n38} constructions for rank 3 to 8")
pg = defaultdict(set)
for c in C:
    pg[c["group"]].add(c["shape"])
bad = {k: (len(pg[k]), v) for k, v in exp["shapes_per_group"].items() if len(pg[k]) != v}
judge("W2", not bad, f"shapes per group, 23 groups: mismatches {bad}")
sd = Counter(s["dim"] for s in S)
judge("W3", all(sd[int(d)] == n for d, n in exp["shapes_per_dim"].items()), f"shapes per dimension {dict(sorted(sd.items()))}")

sets = Counter(tuple(s["groups"]) for s in S if s["dim"] >= 3 and len(s["groups"]) > 1)
allowed = {("A3", "B3"): 3, ("B4", "D4"): 4, ("B4", "D4", "F4"): 3} | {(f"B{n}", f"D{n}"): 2 ** (n - 1) - 1 for n in range(5, 9)}
d4_in_b4 = all("B4" in s["groups"] for s in S if "D4" in s["groups"])
b4f4 = sum(1 for s in S if {"B4", "F4"} <= set(s["groups"]))
judge("W4", dict(sets) == allowed and d4_in_b4 and b4f4 == 3,
      f"shapes made by more than one group: {dict(sets)}; every D4 shape is a B4 shape: {d4_in_b4}; B4 and F4 share {b4f4}")
rd = Counter(s["dim"] for s in S if s["regular"])
judge("W5", all(rd[int(d)] == n for d, n in exp["regular_per_dim"].items()), f"regular per dimension {dict(sorted(rd.items()))}")
byc = {c["construction"]: c for c in C}
badf = [k for k, v in exp["f_vectors"].items() if byc[k]["f_vector"] != v] + \
       [k for k, v in exp["vertices"].items() if byc[k]["vertices"] != v]
judge("W6", not badf, f"{len(exp['f_vectors'])} f-vectors and the E8 vertex count: mismatches {badf}")
judge("W7", all(c["euler_ok"] for c in C), f"Euler's relation on {len(C)} constructions")

fails = defaultdict(list)
n_lat = 0
for k in K:
    c = byc[k["construction"]]
    f = c["f_vector"]
    if k["error"]:
        fails["error"].append(k["construction"])
        continue
    if k["vertices_geom"] != c["vertices"]:
        fails["vertices"].append(k["construction"])
    if c["dim"] >= 2:
        if k["pairs_closer_than_edge"] != 0 or k["edges_geom"] != f[1] or not k["degree_uniform"]:
            fails["edges"].append(k["construction"])
        if not k["all_on_hull"] or k["facets_geom"] != f[-1] or not k["facet_sizes_ok"]:
            fails["facets"].append(k["construction"])
        if k["lattice_f"] is not None:
            n_lat += 1
            if k["lattice_f"] != f:
                fails["all faces"].append(k["construction"])
by_dist, by_shape = defaultdict(set), defaultdict(set)
for k in K:
    if k["distance_fingerprint"]:
        by_dist[k["distance_fingerprint"]].add(k["construction"])
        by_shape[k["shape"]].add(k["construction"])
same_partition = sorted(map(sorted, by_dist.values())) == sorted(map(sorted, by_shape.values()))
kd = Counter(k["dim"] for k in K)
judge("W8", not fails and same_partition,
      f"{len(K)} constructions checked by geometry (per dim {dict(sorted(kd.items()))}), {n_lat} with every face counted; "
      f"failures {dict(fails)}; distance fingerprint gives the same {len(by_shape)} classes as the facet fingerprint: {same_partition}")
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
