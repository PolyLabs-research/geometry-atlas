"""Type B and Kato's exotic Springer theory: verdicts X1-X4 of docs/symmetry/exotic-predictions.md.

Reads data/symmetry/exotic_springer.json (scripts/exotic_springer.jl: exotic Green functions from Chevie's Lusztig-Shoji solver),
stage 4's measured Hilbert series (data/symmetry/ladder4_shapes.parquet) and stage 2's per-representation copy layers
(ladder2_eigenspaces.parquet, representations named by their fake degrees). Writes data/symmetry/exotic_checks.json.
Run: uv run python scripts/exotic_compare.py
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def trim(v):
    v = list(v)
    while v and v[-1] == 0:
        v.pop()
    return v


def parse_list(s):
    return json.loads(s) if isinstance(s, str) else list(s)


def blocks(construction: str) -> tuple[list[int], int]:
    """Block sizes (nonzero coordinate values, in order) and the zero block's size for a B_n ring string (table order:
    node 1 is the short end, Bourbaki node n)."""
    ring = construction.split(":")[1]
    n = len(ring)
    rb = sorted(n + 1 - (i + 1) for i, ch in enumerate(ring) if ch == "1")       # Bourbaki nodes
    long_nodes = [k for k in rb if k < n]
    cuts = [0] + long_nodes
    top = n if n in rb else (long_nodes[-1] if long_nodes else 0)
    if n in rb:
        cuts = cuts + [n]
    sizes = [cuts[i + 1] - cuts[i] for i in range(len(cuts) - 1)]
    zero = 0 if n in rb else n - top
    return sizes, zero


def main() -> None:
    ex = json.loads((OUT / "exotic_springer.json").read_text())
    checks = {}
    # X1
    x1 = {}
    for g, d in ex.items():
        n = int(g[1:])
        names, b = d["charnames"], d["b"]
        i0, iN = b.index(0), b.index(n * n)
        triv_ok = all(trim(d["graded"][i0][j]) == ([1] if j == i0 else []) for j in range(len(names)))
        sign_ok = all(trim(d["graded"][iN][j]) == trim(d["fake"][j]) for j in range(len(names)))
        total_ok = sum(d["hilbert"][iN]) == sum(x * x for x in d["degrees"])
        x1[g] = {"polynomial_nonneg": d["polynomial_nonneg"], "trivial_orbit": triv_ok, "zero_orbit_is_coinvariants": sign_ok,
                 "zero_orbit_total": total_ok}
    checks["X1"] = {"held": all(all(v.values()) for v in x1.values()), "groups": x1}
    # stage 4: measured Hilbert series, one row per shape
    s4 = {}
    for r in pq.read_table(OUT / "ladder4_shapes.parquet").to_pylist():
        if str(r["construction"]).startswith("B") and r["shape"] not in s4:
            s4[r["shape"]] = r
    # stage 2: graded characters, representation -> Counter of copy layers, keyed by the fake-degree exponent multiset
    s2 = defaultdict(dict)
    for e in pq.read_table(OUT / "ladder2_eigenspaces.parquet").to_pylist():
        if not e["fake_degrees"] or not e["copy_layers"]:
            continue
        key = tuple(sorted(e["fake_degrees"]))
        s2[e["shape"]][key] = Counter(e["copy_layers"])
    s2_shapes = {r["shape"]: r for r in pq.read_table(OUT / "ladder2_shapes.parquet").to_pylist()}
    # X2-X4
    x3, x4, x2, rules = [], [], [], []
    for sid, r in sorted(s4.items()):
        g = r["construction"].split(":")[0]
        d = ex[g]
        names = d["charnames"]
        meas = parse_list(r["measured_layers"])
        sat = str(r["saturated"]) == "True"
        hits = [names[i] for i, h in enumerate(d["hilbert"]) if (trim(h) == trim(meas) if sat else trim(h)[:len(meas)] == trim(meas))]
        so_sp = str(r["match"]) == "True"
        x3.append({"shape": sid, "construction": r["construction"], "saturated": sat, "measured": meas, "orbits": hits,
                   "stage4_matched_SO_or_Sp": None})
        sizes, zero = blocks(r["construction"])
        # full graded character where stage 2 has it
        if sid in s2:
            fake_to_char = defaultdict(list)
            for j, fk in enumerate(d["fake"]):
                fake_to_char[tuple(k for k, c in enumerate(fk) for _ in range(c))].append(j)
            meas_char, ambiguous = {}, False
            for key, cnt in s2[sid].items():
                js = fake_to_char.get(key, [])
                if len(js) != 1:
                    ambiguous = True
                    continue
                meas_char[js[0]] = cnt
            top = max(max(c) for c in meas_char.values()) if meas_char else None
            top_chars = [(j, c[top]) for j, c in meas_char.items() if top in c]
            single = len(top_chars) == 1 and top_chars[0][1] == 1
            agree = None
            known = set(meas_char) | {j for j, fk in enumerate(d["fake"])
                                      if len(fake_to_char[tuple(k for k, c in enumerate(fk) for _ in range(c))]) == 1}
            if single:
                xi = top_chars[0][0]
                agree = all(trim(d["graded"][xi][j]) == trim([meas_char.get(j, Counter())[k] for k in range(len(d["graded"][xi][j]) + 20)])
                            for j in range(len(names)) if j in known)
            x4.append({"shape": sid, "construction": r["construction"], "top_layer": top,
                       "top_irreducible": names[top_chars[0][0]] if single else None, "single": single,
                       "ambiguous_fake_degrees": ambiguous, "agree": agree})
            rules.append({"shape": sid, "construction": r["construction"], "blocks": sizes, "zero_block": zero,
                          "orbit": names[top_chars[0][0]] if single else None, "hilbert_orbits": hits})
        if str(r.get("name")) == "cube" or __import__("re").fullmatch(r"\d+-cube", str(r.get("name"))):
            n = int(g[1:])
            x2.append({"shape": sid, "name": r["name"], "orbit_hit": ("." + str(n)) in hits,
                       "agree_full": next((e["agree"] for e in x4 if e["shape"] == sid), None)})
    stage4_both = {}
    for r in pq.read_table(OUT / "ladder4_shapes.parquet").to_pylist():
        if str(r["construction"]).startswith("B"):
            stage4_both.setdefault(r["shape"], []).append(str(r["match"]) == "True")
    for e in x3:
        e["stage4_matched_SO_or_Sp"] = any(stage4_both.get(e["shape"], []))
    neither = [e for e in x3 if not e["stage4_matched_SO_or_Sp"]]
    checks["X2"] = {"held": bool(x2) and all(e["orbit_hit"] and e["agree_full"] in (True, None) for e in x2), "cubes": x2}
    checks["X3"] = {"held": all(e["orbits"] for e in x3), "shapes": len(x3), "with_a_matching_orbit": sum(bool(e["orbits"]) for e in x3),
                    "neither_SO_nor_Sp": len(neither), "neither_with_matching_orbit": sum(bool(e["orbits"]) for e in neither),
                    "no_match": [(e["shape"], e["construction"]) for e in x3 if not e["orbits"]],
                    "orbits_per_shape": dict(Counter(len(e["orbits"]) for e in x3))}
    checks["X4"] = {"held": all(e["single"] and e["agree"] for e in x4), "shapes": len(x4),
                    "single_top": sum(e["single"] for e in x4), "agree": sum(bool(e["agree"]) for e in x4),
                    "ambiguous": sum(e["ambiguous_fake_degrees"] for e in x4),
                    "failures": [(e["shape"], e["construction"], e["top_irreducible"], e["single"], e["agree"]) for e in x4
                                 if not (e["single"] and e["agree"])][:40]}
    checks["read_rules"] = rules
    for k in ("X1", "X2", "X3", "X4"):
        c = checks[k]
        print(k, "HELD" if c["held"] else "FAILED", json.dumps({a: b for a, b in c.items() if a not in ("held", "groups", "cubes")}, default=str)[:1500])
    print("cubes:", json.dumps(checks["X2"]["cubes"], default=str)[:800])
    (OUT / "exotic_checks.json").write_text(json.dumps(checks, indent=1, default=str))


if __name__ == "__main__":
    main()
