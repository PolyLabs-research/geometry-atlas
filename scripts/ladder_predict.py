"""Registered prediction L2 of docs/symmetry/ladder-predictions.md, computed from group data alone.

For every catalogue shape with stored coordinates (dimension 3 to 8): the construction by its largest group W with ringed set R,
the diagram automorphisms preserving R (Aut_R), the number r' of Aut_R-orbits on R, the exponents of W whose basic invariants
are fixed by Aut_R ("even" exponents), and the predicted polynomial degree of the lambda_2 eigenspace: the r'-th smallest even
exponent. Reads only data/coxeter/shapes.parquet and groups.parquet (no coordinates, no spectra).
Writes data/symmetry/ladder_predicted.json.
Run: uv run python scripts/ladder_predict.py
"""

from __future__ import annotations

import itertools
import json
from collections import Counter
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry/ladder_predicted.json"


def automorphisms(rank: int, edges: list) -> list[tuple]:
    """Permutations of the nodes 1..rank that preserve the labelled diagram (pi[i-1] is the image of node i)."""
    E = {(frozenset((a, b)), lab) for a, b, lab in edges}
    out = []
    for p in itertools.permutations(range(1, rank + 1)):
        if {(frozenset((p[a - 1], p[b - 1])), lab) for a, b, lab in edges} == E:
            out.append(p)
    return out


def even_exponents(group: str, exps: list[int], aut_r: list[tuple]) -> list[int] | None:
    """Exponents whose basic invariants are fixed by Aut_R; None where not predicted (F4 with a symmetric ring set)."""
    nontrivial = [p for p in aut_r if any(p[i] != i + 1 for i in range(len(p)))]
    if not nontrivial:
        return sorted(exps)
    kind, n = group[0], int(group[1:])
    if kind in "AE":                      # the automorphism is -w0: invariants of degree k pick up (-1)^k
        return sorted(m for m in exps if m % 2 == 1)
    if kind == "D" and n >= 5:            # the swap of the two short legs changes the sign of the Pfaffian only
        out = sorted(exps)
        out.remove(n - 1)
        return out
    if kind == "D" and n == 4:            # triality: the two degree-4 invariants carry the 2-dimensional representation of S3
        return [1, 5] if len(aut_r) in (3, 6) else [1, 3, 5]
    if kind == "F":
        return None
    raise ValueError(f"unexpected diagram automorphism for {group}")


def orbits(R: set[int], aut_r: list[tuple]) -> int:
    seen, count = set(), 0
    for i in sorted(R):
        if i in seen:
            continue
        count += 1
        seen |= {p[i - 1] for p in aut_r}
    return count


def predict(construction: str, groups: dict) -> dict:
    group, ring = construction.split(":")
    g = groups[group]
    R = {i + 1 for i, ch in enumerate(ring) if ch == "1"}
    aut = automorphisms(g["rank"], json.loads(g["edges"]) if isinstance(g["edges"], str) else g["edges"])
    aut_r = [p for p in aut if {p[i - 1] for i in R} == R]
    r_prime = orbits(R, aut_r)
    ev = even_exponents(group, list(g["exponents"]), aut_r)
    if ev is None and r_prime == 1:       # one orbit: degree 1 whatever the parities (|x|^2 is always fixed)
        ev = [1]
    return {
        "construction": construction,
        "group": group,
        "group_order": g["order"],
        "rings": len(R),
        "aut_r": len(aut_r),
        "r_prime": r_prime,
        "exponents": list(g["exponents"]),
        "even_exponents": ev,
        "predicted_degree": None if ev is None else ev[r_prime - 1],
        "predicted_support_first": None if ev is None else ev[:r_prime],
    }


def main() -> None:
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    stored = set(pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=["shape"]).column("shape").to_pylist())
    shapes = [r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()
              if 3 <= r["dim"] <= 8 and r["shape"] in stored]
    rows = []
    for s in sorted(shapes, key=lambda r: (r["dim"], r["vertices"], r["shape"])):
        cons = [c for c in s["constructions"] if c.split(":")[0] in groups]
        allp = [predict(c, groups) for c in cons]
        best = max(allp, key=lambda p: p["group_order"])      # first construction of the largest group
        vals = {p["predicted_degree"] for p in allp if p["predicted_degree"] is not None}
        rows.append({"shape": s["shape"], "name": s["name"], "dim": s["dim"], "vertices": s["vertices"],
                     **best, "all_constructions": allp, "constructions_agree": len(vals) <= 1})
    summary = {
        "shapes": len(rows),
        "one_orbit (r_prime = 1)": sum(r["r_prime"] == 1 for r in rows),
        "not_predicted (F4, symmetric rings)": [r["shape"] for r in rows if r["predicted_degree"] is None],
        "predicted_degree_counts": dict(sorted(Counter(r["predicted_degree"] for r in rows
                                                       if r["predicted_degree"] is not None).items())),
        "by_group": dict(sorted(Counter(r["group"] for r in rows).items())),
        "constructions_disagree": [r["shape"] for r in rows if not r["constructions_agree"]],
    }
    OUT.write_text(json.dumps({"summary": summary, "shapes": rows}, indent=1))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
