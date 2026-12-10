"""Stop 2 judge: compare data/lie with data/expected/stop-02.json.

  uv run python -m atlas.stop02.judge
"""
import json
from collections import Counter, defaultdict
from math import comb, factorial
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/lie")
exp = json.loads(Path("data/expected/stop-02.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
CART, ALG, ROOTS, REPS, GRP, FORMS = (load(x) for x in ("cartan", "algebras", "roots", "fundamental_reps", "compact_groups", "real_forms"))
S1G = pq.read_table("data/coxeter/groups.parquet").to_pylist()
verdicts = []


def judge(pid, ok, detail):
    verdicts.append({"prediction": pid, "held": bool(ok), "detail": detail})
    print(f"{pid:3s} {'HELD  ' if ok else 'FAILED'} {detail}")


def fam_n(name):
    return name[0], int(name[1:])


def want(table, name):
    """Expected value for a type from a JSON table that mixes exact entries and family formulas."""
    fam, n = fam_n(name)
    if name in exp[table]:
        return exp[table][name]
    return {
        "roots": {"A": n * (n + 1), "B": 2 * n * n, "C": 2 * n * n, "D": 2 * n * (n - 1)},
        "short_roots": {"A": None, "B": 2 * n, "C": 2 * n * (n - 1), "D": None, "E": None},
        "dimension": {"A": n * (n + 2), "B": n * (2 * n + 1), "C": n * (2 * n + 1), "D": n * (2 * n - 1)},
        "coxeter_number": {"A": n + 1, "B": 2 * n, "C": 2 * n, "D": 2 * n - 2},
        "dual_coxeter_number": {"A": n + 1, "B": 2 * n - 1, "C": n + 1, "D": 2 * n - 2},
        "centre": {"A": f"Z{n + 1}", "B": "Z2", "C": "Z2", "D": "Z4" if n % 2 else "Z2xZ2"},
    }[table][fam]


# ---- classification
fin = defaultdict(list)
aff = defaultdict(list)
for c in CART:
    (fin if c["kind"] == "finite" else aff)[c["nodes"]].append(c["name"])
ok = all(sorted(fin[int(r)]) == sorted(v) for r, v in exp["finite_names"].items()) and \
    all(len(fin[int(r)]) == n for r, n in exp["finite_per_rank"].items())
judge("C1", ok, f"finite types per rank {{{', '.join(f'{r}: {len(v)}' for r, v in sorted(fin.items()))}}}")
unnamed = [c["name"] for c in CART if c["name"].startswith("?")]
log = json.loads((OUT / "build_log.json").read_text())
ok = all(len(aff[int(r)]) == n for r, n in exp["affine_per_nodes"].items()) and not unnamed and \
    not log["affine_refs_not_found_by_search"] and log["affine_refs_built"] == sum(len(v) for v in aff.values())
judge("C2", ok, f"affine types per number of nodes {{{', '.join(f'{r}: {len(v)}' for r, v in sorted(aff.items()))}}}; unnamed {unnamed}; "
      f"{log['affine_refs_built']} built from root systems, all found by the search")
missing = [c["name"] for c in CART if c["coxeter_group"] is None and not (c["kind"] == "affine" and c["nodes"] == 2)]
reached = {c["coxeter_group"] for c in CART if c["coxeter_group"]}
target = {g["group"] for g in S1G if (g["kind"] == "finite" and g["crystallographic"]) or g["kind"] == "flat"}
judge("C3", not missing and reached == target, f"{len(CART) - 2} matrices matched to {len(reached)} stop-1 groups; stop-1 groups with labels in "
      f"{{3,4,6}}: {len(target)}; unmatched {missing}; not reached {sorted(target - reached)}; extra {sorted(reached - target)}")

# ---- roots and algebras
bad = [a["algebra"] for a in ALG if a["roots"] != want("roots", a["algebra"]) or a["short_roots"] != want("short_roots", a["algebra"] if a["algebra"] not in ("F4", "G2") else a["algebra"])
       or a["roots"] != 2 * a["stop1_reflections"]]
n_rows = Counter(r["algebra"] for r in ROOTS)
bad += [a["algebra"] for a in ALG if n_rows[a["algebra"]] != a["roots"]]
judge("R1", not bad, f"{len(ALG)} types, {len(ROOTS)} roots in all; root and short-root counts, and roots = 2 x stop-1 reflections: mismatches {bad}")
bad = [a["algebra"] for a in ALG if a["dimension"] != want("dimension", a["algebra"])]
judge("R2", not bad, f"dimensions: mismatches {bad}")
bad = [a["algebra"] for a in ALG if a["coxeter_number"] != want("coxeter_number", a["algebra"]) or a["dual_coxeter_number"] != want("dual_coxeter_number", a["algebra"])]
judge("R3", not bad, f"Coxeter and dual Coxeter numbers: mismatches {bad}")
bad = [a["algebra"] for a in ALG if a["exponents"] != a["stop1_exponents"]]
judge("R4", not bad, f"exponents from root heights = stop-1 exponents: mismatches {bad}")
bad = [a["algebra"] for a in ALG if a["weyl_order"] != a["weyl_order_from_roots"]]
judge("R5", not bad, f"stop-1 group order = rank! x product of marks x det: mismatches {bad}")
bad = [a["algebra"] for a in ALG if a["centre"] != want("centre", a["algebra"])]
judge("R6", not bad, f"centres: mismatches {bad}")

# ---- representations
reps = defaultdict(dict)
for r in REPS:
    reps[r["algebra"]][r["node"]] = r


def classical_dims(name):
    fam, n = fam_n(name)
    if fam == "A":
        return [comb(n + 1, k) for k in range(1, n + 1)]
    if fam == "B":
        return [comb(2 * n + 1, k) for k in range(1, n)] + [2 ** n]
    if fam == "C":
        return [comb(2 * n, k) - (comb(2 * n, k - 2) if k >= 2 else 0) for k in range(1, n + 1)]
    return [comb(2 * n, k) for k in range(1, n - 1)] + [2 ** (n - 1)] * 2


bad = []
for a in ALG:
    nm = a["algebra"]
    got = [reps[nm][k]["dimension"] for k in range(1, a["rank"] + 1)]
    if nm in exp["fundamental_dims"]:
        if sorted(got) != sorted(exp["fundamental_dims"][nm]):
            bad.append(nm)
    elif got != classical_dims(nm):
        bad.append(nm)
    if a["adjoint_dim_by_weyl"] != a["dimension"]:
        bad.append(nm + " adjoint")
judge("F1", not bad, f"{len(REPS)} fundamental dimensions and {len(ALG)} adjoint checks: mismatches {bad}")
minus = {(r["algebra"], r["node"]) for r in REPS if r["minuscule"]}
expect = set()
for a in ALG:
    fam, n = fam_n(a["algebra"])
    nm = a["algebra"]
    if fam == "A":
        expect |= {(nm, k) for k in range(1, n + 1)}
    elif fam == "B":
        expect.add((nm, n))
    elif fam == "C":
        expect.add((nm, 1))
    elif fam == "D":
        expect |= {(nm, 1), (nm, n - 1), (nm, n)}
    elif nm == "E6":
        expect |= {(nm, k) for k in reps[nm] if reps[nm][k]["dimension"] == 27}
    elif nm == "E7":
        expect |= {(nm, k) for k in reps[nm] if reps[nm][k]["dimension"] == 56}
below = [(r["algebra"], r["node"]) for r in REPS if r["dimension"] < r["weyl_orbit"]]
judge("F2", minus == expect and len(minus) == exp["minuscule_pairs"] and not below,
      f"dimension = stop-1 vertex count for {len(minus)} pairs, the expected ones: {minus == expect}; dimension below vertex count: {below}")

# ---- compact groups
per = Counter(g["algebra"] for g in GRP)
bad = {k: (per[k], v) for k, v in exp["compact_groups"].items() if per[k] != v}
judge("K1", not bad and len(GRP) == exp["compact_groups_total"], f"{len(GRP)} compact groups; per-type mismatches {bad}")

# ---- real forms
tw = [c for c in CART if c["kind"] == "affine" and c["order"] is not None and c["order"] > 1]
n_tw_expected = sum(1 for c in CART if c["kind"] == "affine" and not c["name"].endswith("^(1)"))
bad = [c["name"] for c in tw if not (c["dim_check"] and c["comark_check"])]
judge("S1", tw and len(tw) == n_tw_expected and not bad,
      f"{len(tw)} twisted diagrams (of {n_tw_expected}): dimension count and comark sum both agree; mismatches {bad}")
per = Counter(f["algebra"] for f in FORMS)
bad = {k: (per[k], v) for k, v in exp["real_forms"].items() if per[k] != v}
judge("S2", not bad and len(FORMS) == exp["real_forms_total"], f"{len(FORMS)} real forms; per-type mismatches {bad}")
bad = {}
for nm, lst in exp["exceptional_spaces"].items():
    got = sorted((f["fixed"], f["dim_space"]) for f in FORMS if f["algebra"] == nm)
    if got != sorted(map(tuple, lst)):
        bad[nm] = got
judge("S3", not bad, f"12 exceptional symmetric spaces (fixed subalgebra, dimension): mismatches {bad}")
spheres = sorted(f["sphere_dim"] for f in FORMS if f["sphere_dim"] is not None)
judge("S4", spheres == exp["sphere_dims"], f"sphere / hyperbolic space rows in dimensions {spheres}")
bad = []
pos = {a["algebra"]: a["positive_roots"] for a in ALG}
for nm in pos:
    ks = [f["dim_fixed"] for f in FORMS if f["algebra"] == nm]
    if min(ks) != pos[nm] or ks.count(min(ks)) != 1:
        bad.append(nm)
judge("S5", not bad, f"smallest fixed subalgebra = number of positive roots, attained once, in every type: mismatches {bad}")
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
