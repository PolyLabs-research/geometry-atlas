"""Build docs/shapes/shape-explorer.html from data/shapes/relations.json, relations_checks.json and shapes.parquet.

Run: uv run python scripts/explorer_page.py
"""

from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
IN = ROOT / "data/shapes"

# map position of each shape: column = dimension - 2, row = family lane
POS = {
    "2d-0001": (0, 0), "3d-0001": (1, 0), "4d-0001": (2, 0), "5d-0001": (3, 0), "6d-0001": (4, 0), "7d-0001": (5, 0), "8d-0001": (6, 0),
    "3d-0002": (1, 1), "4d-0002": (2, 1), "5d-0002": (3, 1), "6d-0002": (4, 1), "7d-0002": (5, 1), "8d-0002": (6, 1),
    "2d-0002": (0, 1.5),
    "3d-0003": (1, 2), "4d-0004": (2, 2), "5d-0008": (3, 2), "6d-0010": (4, 2), "7d-0012": (5, 2), "8d-0015": (6, 2),
    "2d-0003": (0, 3), "3d-0006": (1, 3), "4d-0007": (2, 3),
    "3d-0007": (1, 4), "4d-0020": (2, 4), "8d-0011": (6, 4),
    "4d-0031": (2, 5),
    "2d-0004": (0, 6), "3d-0009": (1, 6), "4d-0019": (2, 6), "5d-0045": (3, 6),
}
LANES = [(0, "Simplices"), (1, "Orthoplexes"), (2, "Cubes"), (3, "Five-fold symmetry and F4"), (6, "Not regular")]
UNNAMED = {12: "12-corner facet (a 6-gon prism, my reading)", 36: "36-corner facet (6-gon times 6-gon, my reading)",
           48: "48-corner facet (a truncated-octahedron prism, my reading)"}


def main() -> None:
    rel = json.loads((IN / "relations.json").read_text())
    checks = json.loads((IN / "relations_checks.json").read_text())
    hub = {r["shape"]: r for r in pq.read_table(IN / "shapes.parquet").to_pylist()}
    for n in rel["nodes"]:
        n["pos"] = POS[n["id"]]
        h = hub.get(n["id"])
        if h:
            n.update({"diameter": h["diameter"], "distinct": h["distinct_laplace_eigenvalues"], "lambda_2": h["lambda_2"],
                      "stops": h["stops"], "eigen_corners": h["coordinate_residual"] < 1e-9})
    for r in rel["relations"]:
        if r["kind"] == "facet" and r["a"] is None:
            k = len(r["corners"] or [])
            r["a_name"] = UNNAMED.get(k, r["a_name"])
    pred = (ROOT / "docs/shapes/relations-predictions.md").read_text()
    data = {"nodes": rel["nodes"], "relations": rel["relations"], "pictures": rel["pictures"], "lanes": LANES,
            "checks": {k: {"held": v["held"], "parts": v.get("parts"), "rows": len(v.get("rows", []))} for k, v in checks.items()},
            "searches": rel["searches"]}
    blob = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    tpl = (ROOT / "scripts/explorer_template.html").read_text()
    out = ROOT / "docs/shapes/shape-explorer.html"
    out.write_text(tpl.replace("/*DATA*/null", blob))
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size // 1024} KB); predictions file {len(pred)} chars")


if __name__ == "__main__":
    main()
