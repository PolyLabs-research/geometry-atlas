"""The ladder, stage 4: checks S1-S2 of docs/symmetry/ladder4-predictions.md and the read-only items.

Compares each Weyl-group shape's measured layer dimensions (stage 1, data/symmetry/ladder_shapes.parquet) with the Hilbert series
of H*(B_u)^{A(u)}, u regular unipotent in the Levi L_J, from data/symmetry/springer_predicted.json (Chevie; scripts/
springer_export.jl). Saturated shapes are compared in full, others up to their top computed layer.
Writes data/symmetry/ladder4_shapes.parquet and ladder4_checks.json.
Run: uv run python scripts/ladder4_compare.py
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def trim(h: list[int]) -> list[int]:
    h = list(h)
    while h and h[-1] == 0:
        h.pop()
    return h


def main() -> None:
    spr = json.loads((OUT / "springer_predicted.json").read_text())
    pred = {r["shape"]: r for r in json.loads((OUT / "ladder_predicted.json").read_text())["shapes"]}
    s1 = {r["shape"]: r for r in pq.read_table(OUT / "ladder_shapes.parquet").to_pylist()}
    rows = []
    for sid, s in sorted(s1.items(), key=lambda kv: (kv[1]["dim"], kv[1]["corners"], kv[0])):
        g, ring = pred[sid]["construction"].split(":")
        if g[0] not in "ABDEF":
            continue
        measured = list(s["layer_dims"])
        K = len(measured) - 1
        for key in [k for k in spr if k.startswith(g + ":")]:
            rec = spr[key]["shapes"][ring]
            h = trim(rec["hilbert_invariant"])
            trivial = sum(h) == s["corners"]
            if s["saturated"]:
                match = h == measured
            else:
                match = (h + [0] * (K + 1))[: K + 1] == measured
            first_diff = next((k for k in range(max(len(h), len(measured)))
                               if (h[k] if k < len(h) else 0) != (measured[k] if k < len(measured) else 0)), None)
            rows.append({"shape": sid, "name": s["name"], "group": g, "variant": key.split(":")[1],
                         "construction": pred[sid]["construction"], "corners": s["corners"], "saturated": s["saturated"],
                         "class": rec["class"], "dimBu": rec["dimBu"], "Au": rec["Au"], "Au_acts_trivially": trivial,
                         "springer_hilbert": h, "measured_layers": measured, "match": match,
                         "first_difference_degree": None if match else first_diff,
                         "top_measured": K if s["saturated"] else None})
    checks = judge(rows)
    pq.write_table(pa.Table.from_pylist(rows), OUT / "ladder4_shapes.parquet")
    (OUT / "ladder4_checks.json").write_text(json.dumps(checks, indent=1))
    print(json.dumps(checks, indent=1)[:6000])


def judge(rows: list[dict]) -> dict:
    A = [r for r in rows if r["group"][0] == "A"]
    s1f = [r["shape"] for r in A if not r["match"]]
    SL = [r for r in rows if r["group"][0] in "DE"]
    s2_cases = [r for r in SL if r["Au_acts_trivially"]]
    s2f = [{"shape": r["shape"], "construction": r["construction"], "class": r["class"], "saturated": r["saturated"],
            "springer": r["springer_hilbert"], "measured": r["measured_layers"]} for r in s2_cases if not r["match"]]
    by = defaultdict(Counter)
    for r in rows:
        by[f"{r['group'][0]}:{r['variant']}"][("match" if r["match"] else "no match") + (", A(u) trivial" if r["Au_acts_trivially"] else ", A(u) nontrivial")] += 1
    bshapes = defaultdict(dict)
    for r in rows:
        if r["group"][0] == "B":
            bshapes[r["shape"]][r["variant"]] = r["match"]
    bsum = Counter(("SO" if v.get("SO") else "") + ("+" if v.get("SO") and v.get("Sp") else "") + ("Sp" if v.get("Sp") else "")
                   or "neither" for v in bshapes.values())
    fshapes = defaultdict(dict)
    for r in rows:
        if r["group"] == "F4":
            fshapes[r["shape"]][r["variant"]] = r["match"]
    return {
        "S1": {"shapes": len(A), "failures": s1f, "held": not s1f},
        "S2": {"simply_laced_shapes": len(SL), "with_A(u)_trivial": len(s2_cases), "failures": s2f, "held": not s2f},
        "read_not_predicted": {
            "by_type_and_variant": {k: dict(v) for k, v in sorted(by.items())},
            "B_shapes_matched_by": dict(bsum),
            "B_matched_by_neither": sorted(s for s, v in bshapes.items() if not v.get("SO") and not v.get("Sp")),
            "F4_matched_by": {s: v for s, v in sorted(fshapes.items())},
        },
    }


if __name__ == "__main__":
    main()
