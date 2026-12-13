"""Build docs/pascal/orderings.html from data/pascal/orderings_* (made by scripts/orderings_data.py).

Run: uv run python scripts/orderings_page.py
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main() -> None:
    oc = json.loads((ROOT / "data/pascal/orderings_checks.json").read_text())
    for c in oc["checks"]:
        c.pop("failures", None)
    read = {k: oc["read_not_predicted"][k] for k in ("first_row_permutohedron", "first_row_cube", "M_7_5")}
    ex = json.loads((ROOT / "data/pascal/excess_checks.json").read_text())
    for c in ex["checks"]:
        c.pop("failures", None)
    excess = {"checks": ex["checks"], "bins": ex["read_not_predicted"]["bins"], "bands": ex["read_not_predicted"]["bands_distance_1_5"],
              "m7": ex["read_not_predicted"]["m7_rows_10_40"]}
    blob = json.dumps({"checks": oc["checks"], "read": read, "excess": excess}, separators=(",", ":")).replace("</", "<\\/")
    tpl = (ROOT / "scripts/orderings_template.html").read_text()
    out = ROOT / "docs/pascal/orderings.html"
    out.write_text(tpl.replace("/*DATA*/null", blob))
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
