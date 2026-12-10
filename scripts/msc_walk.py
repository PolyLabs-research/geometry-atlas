"""Turn the tree in out/msc_route.json into a walking order: depth-first from 51,
short branches before long ones (ties: stronger link first, then lower code).
Writes docs/route.md.   python3 -I scripts/msc_walk.py out/msc_route.json docs/route.md
"""
import json, re, sys
d = json.load(open(sys.argv[1]))
areas, ev = d["areas"], d["evidence"]
par = {o["area"]: o["from"] for o in d["order"]}
wt = {o["area"]: o["weight"] for o in d["order"]}
kids = {a: [] for a in areas}
for a, p in par.items():
    if p: kids[p].append(a)
def sub(a): return 1 + sum(sub(k) for k in kids[a])
depth = {"51": 0}
walk = []
def go(a):
    walk.append(a)
    for k in sorted(kids[a], key=lambda k: (sub(k), -wt[k], k)):
        depth[k] = depth[a] + 1
        go(k)
go("51")
clean = lambda s: re.sub(r"\\\((.*?)\\\)", r"\1", s).replace("``", '"').replace("''", '"')
def bridge(p, a, n=3):
    items = ev.get(f"{p}>{a}", []) + ev.get(f"{a}>{p}", [])
    items.sort(key=lambda x: (x[0].endswith("XX"), not x[0].endswith("xx"), x[0]))
    return "; ".join(f"{c} {clean(t)[:60]}" for c, t, _ in items[:n])
lines = ["# Route through the 63 MSC2020 areas, starting at Geometry (51)", "",
         "Made by scripts/msc_route.py and scripts/msc_walk.py from data/msc/MSC_2020.csv.",
         "Link = number of classes in one area whose description points at the other (both directions).",
         "Each area is entered from the visited area it is most strongly linked to (maximum spanning tree from 51).",
         "Walking order: depth-first, short branches first. Depth = steps from Geometry along the tree.", "",
         "| Stop | Area | Name | Entered from | Link | Depth | Classes that carry the link (first three) |",
         "|---|---|---|---|---|---|---|"]
for i, a in enumerate(walk):
    p = par[a]
    lines.append(f"| {i} | {a} | {clean(areas[a])} | {p or 'start'} | {wt[a] or ''} | {depth[a]} | {bridge(p, a) if p else ''} |")
open(sys.argv[2], "w").write("\n".join(lines) + "\n")
for i, a in enumerate(walk):
    print(f"{i:2d} {a} d={depth[a]:2d} sub={sub(a):2d} from {par[a] or '--'} w={wt[a]:2d}  {clean(areas[a])[:60]}")
weak = [a for a in walk if par[a] and wt[a] <= 5]
print("links of weight <= 5:", len(weak), weak)
print("max depth:", max(depth.values()), [a for a in walk if depth[a] == max(depth.values())])
print("depth of 03:", depth["03"], " 52:", depth["52"], " 53:", depth["53"], " 14:", depth["14"])
