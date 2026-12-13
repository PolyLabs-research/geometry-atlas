"""Build docs/pascal/forests.html from data/pascal/forests_* (made by scripts/forests_data.py).

Run: uv run python scripts/forests_page.py
"""

from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent


def main() -> None:
    fc = json.loads((ROOT / "data/pascal/forests_checks.json").read_text())
    for c in fc["checks"]:
        c.pop("failures", None)
    rows = pq.read_table(ROOT / "data/pascal/forests_layers.parquet").to_pylist()
    layers = {f"{r['p']}:{r['n']}:{r['k']}": r["orbits_by_size"] for r in rows}
    tc = json.loads((ROOT / "data/pascal/trading_checks.json").read_text())
    for c in tc["checks"]:
        c.pop("failures", None)
    extra = {}
    for r in pq.read_table(ROOT / "data/pascal/trading_layers.parquet").to_pylist():
        for e, m in json.loads(r["extra_over_carries"]):
            extra.setdefault(str(r["p"]), {}).setdefault(str(e), 0)
            extra[str(r["p"])][str(e)] += m
    blob = json.dumps({"checks": fc["checks"], "read": fc["read_not_predicted"], "layers": layers,
                       "trading": {"checks": tc["checks"], "extra": extra}},
                      separators=(",", ":")).replace("</", "<\\/")
    tpl = (ROOT / "scripts/forests_template.html").read_text()
    out = ROOT / "docs/pascal/forests.html"
    out.write_text(tpl.replace("/*DATA*/null", blob))
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
