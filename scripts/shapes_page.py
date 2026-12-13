"""Build docs/shapes/hub-shapes.html from data/shapes/ (made by scripts/shapes_data.py).

Run: uv run python scripts/shapes_page.py
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
IN = ROOT / "data/shapes"

ROWS = [
    ("Simplex family", "one in every dimension: the triangle's kin", ["3d-0001", "4d-0001", "5d-0001", "6d-0001", "7d-0001", "8d-0001"]),
    ("Orthoplex family", "one in every dimension: the octahedron's kin", ["3d-0002", "4d-0002", "5d-0002", "6d-0002", "7d-0002", "8d-0002"]),
    ("Cube family", "one in every dimension", ["3d-0003", "4d-0004", "5d-0008", "6d-0010", "7d-0012", "8d-0015"]),
    ("Exceptional regular shapes", "only in 3 and 4 dimensions: five-fold symmetry (H3, H4) and the 24-cell (F4)",
     ["3d-0006", "3d-0007", "4d-0007", "4d-0020", "4d-0031"]),
    ("Hub shapes that are not regular", "E8's 240 corners and the permutohedra (orderings of 4, 5, 6 things)",
     ["8d-0011", "3d-0009", "4d-0019", "5d-0045"]),
]


def short_stop_names() -> dict[int, str]:
    out = {}
    for line in (ROOT / "README.md").read_text().splitlines():
        m = re.match(r"- Stop (\d+) \((.*?)\)(?:: docs/|\. )", line)
        if m:
            out[int(m.group(1))] = re.split(r"[:;]", m.group(2))[0]
    return out


def areas() -> dict[int, list[str]]:
    rows = {}
    for line in (ROOT / "docs/route.md").read_text().splitlines():
        m = re.match(r"\| (\d+) \| (\d\d) \| ([^|]+?) \|", line)
        if m:
            rows[int(m.group(1))] = [m.group(2), m.group(3).strip()]
    return {k: rows[k] if k <= 5 else rows[k + 1] for k in range(1, 62)}


def main() -> None:
    shapes = pq.read_table(IN / "shapes.parquet").to_pylist()
    pics = json.loads((IN / "pictures.json").read_text())
    checks = json.loads((IN / "checks.json").read_text())
    rec = pq.read_table(IN / "recurring.parquet").to_pylist()
    pp = pq.read_table(IN / "passport.parquet").to_pylist()

    # passport, compact: per shape, per (stop, table): one-row tables keep their values; others keep counts
    passport: dict[str, list] = {}
    groups: dict[tuple, list] = {}
    for x in pp:
        groups.setdefault((x["shape"], x["stop"], x["table"], x["via"]), []).append(x)
    for (sid, stop, table, via), xs in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
        rows = sorted({x["row"] for x in xs})
        entry = {"stop": stop, "table": table, "via": via, "rows": len(rows)}
        if len(rows) == 1:
            entry["values"] = [[x["quantity"], x["value"], x["kind"]] for x in xs]
            ctx = "; ".join(c for c in xs[0]["context"].split("; ") if not c.startswith(("fingerprint=", "distance_fingerprint=", "facet_types=")))
            if ctx:
                entry["context"] = ctx
        else:
            entry["columns"] = sorted({x["quantity"] for x in xs})
            entry["count"] = len(xs)
        passport.setdefault(sid, []).append(entry)

    for s in shapes:
        s["values_total"] = sum(1 for x in pp if x["shape"] == s["shape"])

    per_check = {}
    for c in checks:
        for r in c["rows"]:
            per_check.setdefault(r["shape"], {})[c["check"]] = r

    data = {
        "rows": [{"title": t, "note": n, "shapes": ids} for t, n, ids in ROWS],
        "shapes": shapes,
        "pics": pics,
        "passport": passport,
        "recurring": rec,
        "checks": [{k: v for k, v in c.items() if k != "rows"} for c in checks],
        "per_check": per_check,
        "stop_names": short_stop_names(),
        "areas": areas(),
        "totals": {"values": len(pp), "tables": len({x["table"] for x in pp}), "stops": len({x["stop"] for x in pp})},
    }
    blob = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    tpl = (ROOT / "scripts/shapes_template.html").read_text()
    out = ROOT / "docs/shapes/hub-shapes.html"
    out.write_text(tpl.replace("/*DATA*/null", blob))
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
