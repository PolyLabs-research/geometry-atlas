"""Boxes between the cube and the permutohedron: checks B1-B4 of docs/pascal/boxes-predictions.md.

Every box with sides from 2 to 7, at most 6 sides and at most 2^16 corners: orbits of the Sylow p-subgroups of the
equal-side permutations, enumerated corner by corner (round 2's joining method), against the layer sizes. And a path from
the 9-cube to the permutohedron of 10 things. Writes data/pascal/boxes_*. Single process.
Run: uv run python scripts/boxes_data.py
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from carries_data import chunk_turns  # noqa: E402

OUT = ROOT / "data/pascal"
PRIMES = [2, 3, 5, 7]
INF = 10 ** 9


def digit_sum(m: int, p: int) -> int:
    s = 0
    while m:
        s += m % p
        m //= p
    return s


def vp(x: int, p: int) -> int:
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


def qproduct(sides: list[int]) -> list[int]:
    out = [1]
    for a in sides:
        new = [0] * (len(out) + a - 1)
        for i, v in enumerate(out):
            for t in range(a):
                new[i + t] += v
        out = new
    return out


def group_forced(a: int, m: int, p: int) -> list[int]:
    """f_a(j): least carries over label counts (k_0..k_(a-1)) of m coordinates with side a and coordinate sum j."""
    f = [INF] * (m * (a - 1) + 1)
    for combo in itertools.combinations_with_replacement(range(a), m):
        k = Counter(combo)
        j = sum(combo)
        carries = (sum(digit_sum(k[t], p) for t in range(a)) - digit_sum(m, p)) // (p - 1)
        f[j] = min(f[j], carries)
    return f


def forced(sides: list[int], p: int) -> list[int]:
    c = [0]
    for a, m in sorted(Counter(sides).items()):
        f = group_forced(a, m, p)
        new = [INF] * (len(c) + len(f) - 1)
        for i, x in enumerate(c):
            for j, y in enumerate(f):
                if x + y < new[i + j]:
                    new[i + j] = x + y
        c = new
    return c


def enumerate_forced(sides: list[int], p: int) -> list[int] | None:
    """Smallest orbit exponent in every layer, by joining each corner to its images under every chunk turn."""
    m = len(sides)
    N = int(np.prod(sides))
    stride = np.cumprod([1] + sides[:-1]).astype(np.int64)
    idx = np.arange(N, dtype=np.int64)
    D = (idx[:, None] // stride[None, :]) % np.array(sides)[None, :]
    layer = D.sum(axis=1)
    groups: dict[int, list[int]] = {}
    for j, a in enumerate(sides):
        groups.setdefault(a, []).append(j)
    imgs = []
    for a, pos in groups.items():
        for g in chunk_turns(len(pos), p, together=False):
            D2 = D.copy()
            for t in range(len(pos)):
                D2[:, pos[g[t]]] = D[:, pos[t]]
            imgs.append((D2 * stride[None, :]).sum(axis=1))
    lab = idx.copy()
    if imgs:
        while True:
            new = lab.copy()
            for im in imgs:
                np.minimum(new, lab[im], out=new)
            new = new[new]
            new = new[new]
            if np.array_equal(new, lab):
                break
            lab = new
    size = np.bincount(lab, minlength=N)[lab]
    out = []
    for i in range(int(layer.max()) + 1):
        s = int(size[layer == i].min())
        e = vp(s, p)
        if p ** e != s:
            return None
        out.append(e)
    return out


def main() -> None:
    t0 = time.time()
    fails = {k: [] for k in ("B1", "B2", "B3", "B4")}
    cases = Counter()
    rows = {k: [] for k in ("sides", "p", "layer", "layer_size", "v", "c_enumerated", "c_formula", "extra")}
    box_summary = []
    boxes = [list(s) for k in range(1, 7) for s in itertools.combinations_with_replacement(range(2, 8), k) if np.prod(s) <= 2 ** 16]
    for sides in boxes:
        L = qproduct(sides)
        extra_any = False
        per_p = {}
        for p in PRIMES:
            ce = enumerate_forced(sides, p)
            cf = forced(sides, p)
            cases["B2"] += 1
            if ce is None or ce != cf:
                fails["B2"].append([sides, p, ce, cf])
                ce = ce or cf
            v = [vp(x, p) for x in L]
            for i in range(len(L)):
                cases["B1"] += 1
                if ce[i] > v[i]:
                    fails["B1"].append([sides, p, i, ce[i], v[i]])
                if v[i] > ce[i]:
                    extra_any = True
                for key, val in (("sides", ",".join(map(str, sides))), ("p", p), ("layer", i), ("layer_size", str(L[i])), ("v", v[i]),
                                 ("c_enumerated", ce[i]), ("c_formula", cf[i]), ("extra", v[i] - ce[i])):
                    rows[key].append(val)
            per_p[p] = sum(v) - sum(ce)
        kind = "cube" if all(a == 2 for a in sides) else "one side" if len(sides) == 1 else \
               ("equal sides" if len(set(sides)) == 1 else "all different" if len(set(sides)) == len(sides) else "mixed")
        box_summary.append({"sides": ",".join(map(str, sides)), "kind": kind, "corners": int(np.prod(sides)), "extra_somewhere": extra_any,
                            "extra_by_prime": json.dumps(per_p)})
        cases["B3"] += 1
        expect_none = all(a == 2 for a in sides) or len(sides) == 1
        if extra_any == expect_none:
            fails["B3"].append([sides, extra_any])
    print(f"{len(boxes)} boxes [{time.time() - t0:.0f}s]")

    # the path from the 9-cube to the permutohedron of 10 things
    path = []
    for t in range(0, 9):
        sides = [2] * (9 - t) + list(range(3, t + 3))
        L = qproduct(sides)
        tot_c = tot_v = 0
        per = {}
        for p in PRIMES:
            c = forced(sides, p)
            v = [vp(x, p) for x in L]
            if int(np.prod(sides)) <= 800_000:
                ce = enumerate_forced(sides, p)
                cases["B2"] += 1
                if ce != c:
                    fails["B2"].append(["path", t, p])
            per[p] = {"forced": sum(c), "total": sum(v), "layers_with_extra": sum(1 for a, b in zip(c, v) if b > a)}
            tot_c += sum(c)
            tot_v += sum(v)
        path.append({"step": t, "sides": ",".join(map(str, sides)), "corners": int(np.prod(sides)), "forced": tot_c, "total": tot_v,
                     "share_forced": tot_c / tot_v if tot_v else None, "by_prime": json.dumps(per)})
        print(f"  path step {t}: sides {sides} share forced {tot_c}/{tot_v} [{time.time() - t0:.0f}s]")
    shares = [r["share_forced"] for r in path]
    cases["B4"] += 1
    if not (abs(shares[0] - 1) < 1e-12 and shares[-1] == 0 and all(shares[i + 1] <= shares[i] + 1e-12 for i in range(len(shares) - 1))):
        fails["B4"].append([round(x, 4) for x in shares])

    pq.write_table(pa.table(rows), OUT / "boxes_layers.parquet", compression="zstd")
    pq.write_table(pa.Table.from_pylist(box_summary), OUT / "boxes_summary.parquet")
    pq.write_table(pa.Table.from_pylist(path), OUT / "boxes_path.parquet")
    statements = {"B1": "symmetry is a lower bound: forced exponent <= actual exponent in every layer",
                  "B2": "forced exponent = least multinomial carries, added over side lengths (formula = enumeration)",
                  "B3": "no extra divisibility (p <= 7) exactly for cubes and one-side boxes",
                  "B4": "along the path 9-cube -> permutohedron of 10, the forced share never rises, from 1 to 0 (less sure)"}
    checks = [{"check": k, "statement": v, "cases_checked": cases[k], "held": cases[k] > 0 and not fails[k],
               "failures": fails[k][:12], "failure_count": len(fails[k])} for k, v in statements.items()]
    # read: does extra ever appear in a layer made of a single type of corner?
    def n_types(sides: list[int], i: int) -> int:
        per = []
        for a, m in sorted(Counter(sides).items()):
            opts = Counter(sum(cmb) for cmb in itertools.combinations_with_replacement(range(a), m))
            per.append(opts)
        ways = {0: 1}
        for opts in per:
            nw = Counter()
            for s0, w in ways.items():
                for j, c in opts.items():
                    nw[s0 + j] += w * c
            ways = nw
        return ways.get(i, 0)
    single = mixed = mixed_extra = single_extra = 0
    for sides_s, layer, extra in zip(rows["sides"], rows["layer"], rows["extra"]):
        k = n_types(list(map(int, sides_s.split(","))), layer)
        if k == 1:
            single += 1
            single_extra += extra > 0
        else:
            mixed += 1
            mixed_extra += extra > 0
    kinds = Counter((b["kind"], b["extra_somewhere"]) for b in box_summary)
    read = {"boxes": len(boxes), "kinds": {f"{k}|{'extra' if e else 'none'}": n for (k, e), n in sorted(kinds.items())},
            "path_shares": shares, "single_type_layers": single, "single_type_with_extra": single_extra,
            "mixed_layers": mixed, "mixed_with_extra": mixed_extra}
    (OUT / "boxes_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": read}, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:4])
    print(json.dumps(read, indent=1))
    print(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
