"""Input for scripts/springer_export.jl: the ring strings of every catalogue shape, grouped by its largest Weyl group.
Run: uv run python scripts/springer_needed.py > needed.json"""
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
need = defaultdict(set)
for p in json.loads((ROOT / "data/symmetry/ladder_predicted.json").read_text())["shapes"]:
    if p["group"][0] in "ABDEF":
        need[p["group"]].add(p["construction"].split(":")[1])
print(json.dumps({g: sorted(v) for g, v in sorted(need.items())}))
