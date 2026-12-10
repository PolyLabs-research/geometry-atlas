"""Inspect out/msc_route.json: top neighbours per area, tree robustness, edge evidence."""
import json, sys
from math import sqrt
d = json.load(open(sys.argv[1])); mode = sys.argv[2]
areas, size = d["areas"], d["size"]
W = {tuple(k.split("|")): v for k, v in d["links"].items()}
def w(a, b): return W.get(tuple(sorted((a, b))), 0)
order = d["order"]
if mode == "top":
    for o in order:
        a = o["area"]
        nb = sorted(((w(a, b), b) for b in areas if b != a), reverse=True)[:4]
        print(a, f"from {o['from']} w={o['weight']:2d} |", "  ".join(f"{b}:{x}" for x, b in nb))
if mode == "norm":
    # same tree-growing with weights divided by sqrt(size*size); compare parent sets
    def wn(a, b): return w(a, b) / sqrt(size[a] * size[b])
    vis, par = ["51"], {}
    left = sorted(set(areas) - {"51"})
    seq = []
    while left:
        best = max(((max(wn(u, v) for u in vis), v) for v in left))
        v = best[1]; u = max(vis, key=lambda x: wn(x, v))
        par[v] = u; vis.append(v); left.remove(v); seq.append(v)
    raw = {o["area"]: o["from"] for o in order if o["from"]}
    same = [v for v in par if {v, par[v]} == {v, raw[v]} or raw.get(par[v]) == v]
    print("normalised order:", " ".join(seq))
    print("tree edges shared with raw tree:", sum(1 for v in par if frozenset((v, par[v])) in {frozenset((x, raw[x])) for x in raw}), "of 62")
    for v in seq:
        if frozenset((v, par[v])) not in {frozenset((x, raw[x])) for x in raw}:
            print(f"  differs: {v} from {par[v]} (raw tree: {v} from {raw[v]})  raw w={w(v, par[v])} vs {w(v, raw[v])}")
if mode == "evid":
    ev = d["evidence"]
    for o in order[1:]:
        a, p = o["area"], o["from"]
        print(f"\n== {p} {areas[p][:40]}  ->  {a} {areas[a][:40]}  (w={o['weight']})")
        items = [(c, t, r) for c, t, r in ev.get(f"{p}>{a}", [])] + [(c, t, r) for c, t, r in ev.get(f"{a}>{p}", [])]
        items.sort(key=lambda x: (len(x[0].replace('-', '').rstrip('xX')) > 3, x[0]))
        for c, t, r in items[:5]:
            print(f"   {c}  {t[:70]}  -> {','.join(r[:3])}")
if mode == "multi":
    # grow the same tree from a block of start areas instead of 51 alone
    start = sys.argv[3].split(",")
    vis, par = list(start), {s: None for s in start}
    left = sorted(set(areas) - set(start))
    while left:
        cand = []
        for v in left:
            u = max(vis, key=lambda x: (w(x, v), -int(x)))
            cand.append(((w(u, v), sum(w(x, v) for x in vis), -int(v)), v, u))
        _, v, u = max(cand)
        par[v] = u; vis.append(v); left.remove(v)
    def depth(a): return 0 if par[a] is None else 1 + depth(par[a])
    def path(a): return [a] if par[a] is None else path(par[a]) + [a]
    raw = {o["area"]: o["from"] for o in order}
    print("start block:", start)
    print("entered directly from the block:", [(v, par[v], w(v, par[v])) for v in par if par[v] in start])
    print("links that differ from the 51-only tree:", [(v, par[v], "was", raw[v]) for v in par if par[v] and frozenset((v, par[v])) not in {frozenset((x, raw[x])) for x in raw if raw[x]}])
    for t in ("11", "14", "20", "05", "03", "60", "68"):
        print(f"  path to {t}: {' > '.join(path(t))}")
    dd = sorted(((depth(a), a) for a in areas), reverse=True)
    print("deepest:", dd[:5], " mean depth:", round(sum(x for x, _ in dd) / len(dd), 2))
