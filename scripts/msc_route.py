"""Build the link graph of MSC2020 top-level areas from the file's own
cross-references, and grow a route (maximum spanning tree) from area 51.

Run:  python3 -I scripts/msc_route.py data/msc/MSC_2020.csv out_dir
Standard library only. The CSV is read as data, never executed.
"""
import csv, json, re, sys
from collections import defaultdict

src, out = sys.argv[1], sys.argv[2]
START = "51"
REF = re.compile(r"(?<![\d-])(\d\d)(-XX|-\d\d|[A-Z]xx|[A-Z]\d\d)(?![\dA-Za-z])")

rows = []
with open(src, encoding="latin-1", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t", quotechar='"'):
        rows.append((r["code"].strip(), r["text"].strip(), r["description"].strip()))

areas = {c[:2]: t for c, t, _ in rows if c.endswith("-XX")}
size = defaultdict(int)                      # five-character classes per area
for c, _, _ in rows:
    if re.fullmatch(r"\d\d[A-Z]\d\d", c):
        size[c[:2]] += 1

direct = defaultdict(int)                    # (from area, to area) -> classes pointing
evidence = defaultdict(list)                 # (from, to) -> [(code, text, [targets])]
unknown = set()
for code, text, desc in rows:
    a = code[:2]
    hits = defaultdict(list)
    for m in REF.finditer(desc):
        b = m.group(1)
        if b == a:
            continue
        if b not in areas:
            unknown.add((code, m.group(0)))
            continue
        hits[b].append(m.group(0))
    for b, refs in hits.items():
        direct[(a, b)] += 1
        evidence[(a, b)].append((code, text, refs))

w = defaultdict(int)
for (a, b), n in direct.items():
    w[frozenset((a, b))] += n
def W(a, b): return w.get(frozenset((a, b)), 0)

# Prim from START: strongest single link to the visited set; ties -> larger total link, then code.
visited, order = [START], [(START, None, 0)]
left = sorted(set(areas) - {START})
while left:
    best = None
    for v in left:
        u = max(visited, key=lambda x: (W(x, v), -int(x)))
        key = (W(u, v), sum(W(x, v) for x in visited), -int(v))
        if best is None or key > best[0]:
            best = (key, v, u)
    (wt, _, _), v, u = best
    order.append((v, u if wt > 0 else None, wt))
    visited.append(v); left.remove(v)

deg = {a: sum(W(a, b) for b in areas if b != a) for a in areas}
result = {
    "n_areas": len(areas), "areas": areas, "size": dict(size), "degree": deg,
    "links": {"|".join(sorted(k)): v for k, v in sorted(w.items(), key=lambda kv: -kv[1])},
    "direct": {f"{a}>{b}": n for (a, b), n in direct.items()},
    "order": [{"step": i, "area": v, "name": areas[v], "from": u, "weight": wt}
              for i, (v, u, wt) in enumerate(order)],
    "evidence": {f"{a}>{b}": ev for (a, b), ev in evidence.items()},
    "unknown_refs": sorted(unknown),
}
with open(f"{out}/msc_route.json", "w") as f:
    json.dump(result, f, indent=1, ensure_ascii=False)

print("areas:", len(areas), " rows:", len(rows), " links:", len(w), " unknown refs:", len(unknown))
for i, (v, u, wt) in enumerate(order):
    print(f"{i:2d}  {v}  {areas[v][:58]:58s}  from {u or '--'}  w={wt:3d}  deg={deg[v]:3d}  size={size[v]}")
