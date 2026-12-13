"""Build docs/symmetry/slowest-drawing.html from data/symmetry/drawings.json (scripts/drawings_data.py) and the open-shapes and
beyond-catalogue data.

Run: uv run python scripts/drawings_page.py
"""

from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
SYM = ROOT / "data/symmetry"


def main() -> None:
    dr = json.loads((SYM / "drawings.json").read_text())
    grid = [{k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items() if k in ("w0", "w1", "w2", "P", "lambda_2", "mu_sym", "ring_eigenvalue")}
            for r in pq.read_table(SYM / "open_grid.parquet").to_pylist()]
    curve = [{"w0": r["w0"], "w1": r["w1"], "w2": r["w2"], "theta": r["theta"]} for r in pq.read_table(SYM / "open_curve.parquet").to_pylist()
             if r["convex"]]
    oc = json.loads((SYM / "open_checks.json").read_text())
    bc = json.loads((SYM / "beyond_checks.json").read_text())
    checks = []
    for src, data in (("beyond", bc["checks"]), ("open", oc["checks"]), ("page", dr["checks"])):
        for c in data:
            checks.append({"src": src, "check": c["check"], "statement": c["statement"], "cases": c["cases_checked"], "held": c["held"]})
    read = oc["read_not_predicted"]
    starve = []
    for name, recs in read["starvation_unregistered"].items():
        for r in recs:
            e = r["eps"]["0.01"]
            starve.append({"shape": name, "kinds": len(r["kinds"]), "clusters": r["clusters"], "P": e["P"], "mult": e["mult"],
                           "share": round(e["cluster_share"], 4)})
    blob = {"shapes": dr["shapes"], "grid": grid, "curve": curve, "checks": checks,
            "open": {"threshold": read["threshold_join_weight"], "grid_share": read["grid_share_P"],
                     "plain": read["grand_antiprism_plain"], "orbits": {k: {kk: v[kk] for kk in ("fails", "plain_lambda_2", "plain_next")}
                                                                       for k, v in read["orbits"].items()}, "starve": starve}}
    text = json.dumps(blob, separators=(",", ":")).replace("</", "<\\/")
    tpl = (ROOT / "scripts/drawings_template.html").read_text()
    out = ROOT / "docs/symmetry/slowest-drawing.html"
    out.write_text(tpl.replace("/*DATA*/null", text))
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
