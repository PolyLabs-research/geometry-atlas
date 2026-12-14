"""Type B and Kato's exotic Springer theory, third registration: check X6 of docs/symmetry/exotic-predictions-3.md.

The rule: blocks nu (nonzero values) and zero block z give the exotic orbit (lambda, mu) with lambda = (z) and min(nu_i, z) for
every block, and mu = the positive excesses nu_i - z. Tested on stage 4's Hilbert series for the type-B shapes with n = 7, 8.
Writes data/symmetry/exotic_rule.json.
Run: uv run python scripts/exotic_rule.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_compare import blocks, parse_list, trim  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def rule(sizes: list[int], z: int) -> str:
    lam = sorted([p for p in [z] + [min(s, z) for s in sizes] if p > 0], reverse=True)
    mu = sorted([s - z for s in sizes if s > z], reverse=True)
    return "".join(map(str, lam)) + "." + "".join(map(str, mu))


def main() -> None:
    ex = json.loads((OUT / "exotic_springer.json").read_text())
    seen, rows = set(), []
    for r in pq.read_table(OUT / "ladder4_shapes.parquet").to_pylist():
        if not str(r["construction"]).startswith("B") or r["shape"] in seen:
            continue
        seen.add(r["shape"])
        g = r["construction"].split(":")[0]
        n = int(g[1:])
        if n not in (7, 8):
            continue
        d = ex[g]
        sizes, z = blocks(r["construction"])
        xi = rule(sizes, z)
        meas = parse_list(r["measured_layers"])
        sat = str(r["saturated"]) == "True"
        i = d["charnames"].index(xi)
        h = trim(d["hilbert"][i])
        ok = h == trim(meas) if sat else h[:len(meas)] == trim(meas)
        rows.append({"shape": r["shape"], "construction": r["construction"], "blocks": sizes, "zero_block": z, "orbit": xi,
                     "saturated": sat, "holds": ok})
    checks = {"held": all(e["holds"] for e in rows), "shapes": len(rows), "holds": sum(e["holds"] for e in rows),
              "failures": [(e["shape"], e["construction"], e["orbit"]) for e in rows if not e["holds"]]}
    print("X6", "HELD" if checks["held"] else "FAILED", json.dumps(checks))
    (OUT / "exotic_rule.json").write_text(json.dumps({"checks": checks, "shapes": rows}, indent=1))


if __name__ == "__main__":
    main()
