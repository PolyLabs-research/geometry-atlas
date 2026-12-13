"""Build docs/pascal/pascal-cube.html from data/pascal/ (made by scripts/pascal_data.py).

Run: uv run python scripts/pascal_page.py
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main() -> None:
    summary = json.loads((ROOT / "data/pascal/summary.json").read_text())
    checks = json.loads((ROOT / "data/pascal/checks.json").read_text())
    for c in checks:
        c.pop("failures", None)
    import pyarrow.parquet as pq
    cc = json.loads((ROOT / "data/pascal/carries_checks.json").read_text())
    for c in cc["checks"]:
        c.pop("failures", None)
    layers = [r for r in pq.read_table(ROOT / "data/pascal/carries_layers.parquet").to_pylist() if r["n"] <= 12]
    carries = {"checks": cc["checks"], "read": cc["read_not_predicted"],
               "layers": {f"{r['p']}:{r['n']}:{r['k']}": [r["smallest_orbit"], r["smallest_count"], r["sizes"]] for r in layers}}
    blob = json.dumps({"summary": summary, "checks": checks, "carries": carries}, separators=(",", ":")).replace("</", "<\\/")
    tpl = (ROOT / "scripts/pascal_template.html").read_text()
    out = ROOT / "docs/pascal/pascal-cube.html"
    out.write_text(tpl.replace("/*DATA*/null", blob))
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
