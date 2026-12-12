"""Stop 61 build: mathematics education (a learning path through the atlas). Writes data/education/."""
from __future__ import annotations

import json
import re
import time
from collections import deque
from functools import lru_cache
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

OUT = Path("data/education")
LAST = 60


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def named_stops(text, k):
    named = set()
    for m in re.finditer(r"[Ss]tops? ((?:\d+(?:, | and | to |, and )?)+)", text):
        named |= {int(x) for x in re.findall(r"\d+", m.group(1))}
    named.discard(k)
    return {t for t in named if 1 <= t <= LAST}


def syllables(word):
    w = word.lower()
    n = len(re.findall(r"[aeiouy]+", w))
    if w.endswith("e") and not w.endswith(("le", "ee")) and n > 1:
        n -= 1
    return max(n, 1)


def flesch(text):
    text = re.sub(r"`[^`]*`|\|[^\n]*\||#+ |\*", " ", text)
    sentences = [s for s in re.split(r"[.!?]+(?:\s|$)|\n\s*\n|\n- ", text) if re.search(r"[A-Za-z]", s)]
    words = re.findall(r"[A-Za-z]+", text)
    if not words or not sentences:
        return None, 0, 0
    return 206.835 - 1.015 * len(words) / len(sentences) - 84.6 * sum(syllables(w) for w in words) / len(words), len(words), len(sentences)


def main():
    t0 = time.time()
    log = {}
    OUT.mkdir(parents=True, exist_ok=True)
    edges, forward = {}, []
    for k in range(1, LAST + 1):
        names = named_stops(Path(f"docs/stop-{k:02d}-report.md").read_text(), k)
        edges[k] = sorted(t for t in names if t < k)
        forward += [(k, t) for t in names if t > k]
    write([{"stop": k, "names": t} for k in edges for t in edges[k]], OUT / "prerequisite_edges.parquet")

    closure = {}
    for k in range(1, LAST + 1):
        seen, todo = set(), list(edges[k])
        while todo:
            t = todo.pop()
            if t not in seen:
                seen.add(t)
                todo += edges[t]
        closure[k] = seen

    def dist_to_1(k):
        if k == 1:
            return 0
        d, q = {k: 0}, deque([k])
        while q:
            s = q.popleft()
            for t in edges[s]:
                if t not in d:
                    d[t] = d[s] + 1
                    if t == 1:
                        return d[t]
                    q.append(t)
        return None

    @lru_cache(maxsize=None)
    def longest(k):
        best = (1, (k,))
        for t in edges[k]:
            n, path = longest(t)
            if n + 1 > best[0]:
                best = (n + 1, (k,) + path)
        return best

    reuse = {t: sum(1 for s in closure if t in closure[s]) for t in range(1, LAST + 1)}
    srow = []
    for k in range(1, LAST + 1):
        n, path = longest(k)
        srow.append({"stop": k, "names_earlier": len(edges[k]), "prerequisites": len(closure[k]), "has_stop1": 1 in closure[k] or k == 1, "steps_to_stop1": dist_to_1(k),
                     "longest_chain": n, "chain": json.dumps(list(path)), "later_stops_needing_it": reuse[k]})
    write(srow, OUT / "stops.parquet")

    rrow = []
    for k in range(1, LAST + 1):
        rep = Path(f"docs/stop-{k:02d}-report.md").read_text()
        m = re.search(r"^## The pieces, in plain terms\n(.*?)(?=^## |\Z)", rep, flags=re.S | re.M)
        if not m:
            continue
        fp, wp, sp = flesch(m.group(1))
        fd, wd, sd = flesch(Path(f"docs/stop-{k:02d}-predictions.md").read_text())
        rrow.append({"stop": k, "plain_flesch": fp, "plain_words": wp, "plain_sentences": sp, "predictions_flesch": fd, "predictions_words": wd, "predictions_sentences": sd})
    write(rrow, OUT / "readability.parquet")

    best = max(srow, key=lambda r: r["longest_chain"])
    order = sorted(range(2, LAST + 1), key=lambda t: -reuse[t])
    log.update({"forward_references": forward, "longest_chain": best["longest_chain"], "longest_chain_path": json.loads(best["chain"]),
                "reuse_top": [(t, reuse[t]) for t in [1] + order[:6]], "steps_to_stop1_counts": {str(d): sum(1 for r in srow if r["steps_to_stop1"] == d) for d in range(0, 6)},
                "edges": sum(len(v) for v in edges.values()), "reports_with_plain_terms": len(rrow)})
    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(json.dumps(log)[:1500])


if __name__ == "__main__":
    main()
