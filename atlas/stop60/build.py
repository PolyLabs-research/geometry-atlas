"""Stop 60 build: history and biography. Writes data/history/."""
from __future__ import annotations

import json
import time
from collections import defaultdict
from pathlib import Path
from statistics import median

import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import spearmanr

from atlas.history import borrowed_section, names_in, resolve, zim

OUT = Path("data/history")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def main():
    t0 = time.time()
    log = {}
    OUT.mkdir(parents=True, exist_ok=True)
    mentions = []
    for k in range(1, 60):
        names = names_in(borrowed_section(Path(f"docs/stop-{k:02d}-predictions.md").read_text()))
        mentions += [{"stop": k, "name": n} for n in dict.fromkeys(names)]
    write(mentions, OUT / "mentions.parquet")
    distinct = sorted({m["name"] for m in mentions})
    archive = zim.Archive(zim.ZIM)
    prow = []
    for i, n in enumerate(distinct):
        r = resolve(archive, n)
        stops = sorted({m["stop"] for m in mentions if m["name"] == n})
        prow.append({"name": n, "page": r["page"], "birth": r["birth"], "how": r["how"], "scientist": r["scientist"], "stops": json.dumps(stops), "stop_count": len(stops), "lead": r["lead"]})
        if i % 50 == 0:
            print(f"    {i} of {len(distinct)} [{time.time() - t0:.0f}s]", flush=True)
    write(prow, OUT / "people.parquet")
    res = [p for p in prow if p["birth"] is not None]
    by_page = {}
    for p in res:
        q = by_page.setdefault(p["page"], {"page": p["page"], "birth": p["birth"], "names": [], "stops": set(), "scientist": p["scientist"]})
        q["names"].append(p["name"])
        q["stops"] |= set(json.loads(p["stops"]))
    people = sorted(by_page.values(), key=lambda q: q["birth"])
    write([{"page": q["page"], "birth": q["birth"], "names": json.dumps(q["names"]), "stops": json.dumps(sorted(q["stops"])), "stop_count": len(q["stops"]), "scientist": q["scientist"]} for q in people],
          OUT / "timeline.parquet")
    per_stop = defaultdict(list)
    for q in people:
        for s in q["stops"]:
            per_stop[s].append(q["birth"])
    srow = [{"stop": s, "people": len(v), "median_birth": float(median(v)), "earliest": min(v), "latest": max(v)} for s, v in sorted(per_stop.items())]
    write(srow, OUT / "stops.parquet")
    rho, pval = spearmanr([r["stop"] for r in srow], [r["median_birth"] for r in srow])
    births = [q["birth"] for q in people]
    cent = defaultdict(int)
    for b in births:
        cent[(b - 1) // 100 * 100 + 1 if b > 0 else -1] += 1
    log.update({"mentions": len(mentions), "distinct_names": len(distinct), "resolved_names": len(res), "people": len(people), "earliest": people[0]["page"] if people else None,
                "earliest_birth": births[0] if births else None, "latest": people[-1]["page"] if people else None, "latest_birth": births[-1] if births else None,
                "median_birth": float(median(births)), "centuries": {str(k): v for k, v in sorted(cent.items())}, "spearman": float(rho), "spearman_p": float(pval),
                "most_borrowed": [(q["page"], len(q["stops"])) for q in sorted(people, key=lambda q: -len(q["stops"]))[:8]],
                "scientist_share": sum(1 for q in people if q["scientist"]) / len(people), "unresolved_how": {h: sum(1 for p in prow if p["how"] == h) for h in ("no page", "disambiguation", "no birth year")}})
    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1, default=str)
    print(json.dumps(log, default=str)[:2500])


if __name__ == "__main__":
    main()
