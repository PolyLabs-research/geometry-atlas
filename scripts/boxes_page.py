"""Build docs/pascal/boxes.html from data/pascal/boxes_* (made by scripts/boxes_data.py).

Run: uv run python scripts/boxes_page.py
"""

from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent


def main() -> None:
    bc = json.loads((ROOT / "data/pascal/boxes_checks.json").read_text())
    for c in bc["checks"]:
        c.pop("failures", None)
    enum = defaultdict(dict)
    for r in pq.read_table(ROOT / "data/pascal/boxes_layers.parquet").to_pylist():
        enum[f"{r['sides']}|{r['p']}"][r["layer"]] = r["c_enumerated"]
    enumerated = {k: ",".join(str(v[i]) for i in range(len(v))) for k, v in enum.items()}
    path = pq.read_table(ROOT / "data/pascal/boxes_path.parquet").to_pylist()
    blob = json.dumps({"checks": bc["checks"], "read": bc["read_not_predicted"], "path": path, "enumerated": enumerated},
                      separators=(",", ":")).replace("</", "<\\/")
    tpl = (ROOT / "scripts/boxes_template.html").read_text()
    out = ROOT / "docs/pascal/boxes.html"
    out.write_text(tpl.replace("/*DATA*/null", blob))
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
