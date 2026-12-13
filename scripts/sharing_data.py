"""Do less symmetric shapes share fewer numbers across fields? Checks C1-C2 of docs/symmetry/sharing-predictions.md.

Reads every stop's tables, keeps the 16 that measured both regular and non-regular shapes (one row per shape), and compares,
per shape, how often two stops share a value against a size-matched baseline. Writes data/symmetry/. Single process.
Run: uv run python scripts/sharing_data.py
"""

from __future__ import annotations

import json
import math
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
SKIP = {"expected", "shapes", "collection", "education", "msc", "sources", "history", "pascal", "coxeter", "symmetry"}
ID = re.compile(r"^\dd-\d{4}$")
ECHO = re.compile(r"stop\d|stop_?\d|expected|recalled|predicted|bound|error|residual|difference|departure|spread|standard_|relative|"
                  r"tolerance|_ok$|matches|agree|equals|seconds|step|^i$|^row|^n$|^t$|^p$|from_|exact_|theory|formula|least_energy|"
                  r"at_least|at_most")
BASIC = re.compile(r"^(dim|vertices|corners|edges|faces|facets|cells|points|degree|vertex_degree|surface_dim|tour|ip_status)$|"
                   r"radius|volume|area|surface_from|edge_length|group_order|vertices|corner")
PARTNERS = 5
PERMS = 10_000


def key(v: float) -> float:
    return float(f"{v:.6g}")


def collect(shapes: dict, by_name: dict, stop_of: dict, common_only: bool):
    """values[(shape, stop)] = set of rounded result values, from tables with one row per shape."""
    values = defaultdict(set)
    tables = []
    for f in sorted((ROOT / "data").rglob("*.parquet")):
        rel = f.relative_to(ROOT / "data")
        if rel.parts[0] in SKIP or any(x.startswith("first_run") for x in rel.parts):
            continue
        stop = stop_of.get(rel.parts[0])
        if stop is None:
            continue
        t = pq.read_table(f)
        names = t.schema.names
        strs = [c for c in names if str(t.schema.field(c).type) in ("string", "large_string")]
        k = next((c for c in ("shape", "stop1_shape", "stop1_shape_id") if c in strs
                  and any(isinstance(v, str) and ID.match(v) for v in t.column(c).to_pylist())), None)
        mapping = None
        if k is None:
            k = next((c for c in ("solid", "graph", "polytope", "name") if c in strs and any(v in by_name for v in t.column(c).to_pylist())), None)
            mapping = by_name
        if k is None:
            continue
        rows = t.to_pylist()
        ids = [r[k] if mapping is None else mapping.get(r[k]) for r in rows]
        cnt = Counter(i for i in ids if i in shapes)
        one = {i for i, c in cnt.items() if c == 1 and 3 <= shapes[i]["dim"] <= 8}
        cols = [c for c in names if c != k and (pa.types.is_integer(t.schema.field(c).type) or pa.types.is_floating(t.schema.field(c).type))
                and not ECHO.search(c) and not BASIC.search(c)]
        if not one or not cols:
            continue
        reg = sum(1 for i in one if shapes[i]["regular"])
        if common_only and not (reg and len(one) - reg):
            continue
        tables.append((stop, str(rel.with_suffix("")), reg, len(one) - reg, cols))
        for r, i in zip(rows, ids):
            if i not in one:
                continue
            for c in cols:
                v = r[c]
                if v is None or (isinstance(v, float) and not math.isfinite(v)) or abs(v) < 1e-6:
                    continue
                values[(i, stop)].add(key(float(v)))
    return values, tables


def lifts(values: dict, shapes: dict, whole_ok: bool = True):
    vals = values if whole_ok else {k: {v for v in s if abs(v - round(v)) > 1e-9} for k, s in values.items()}
    stops_of = defaultdict(set)
    for (s, st), vs in vals.items():
        if vs:
            stops_of[s].add(st)
    out = []
    for s, sts in stops_of.items():
        if len(sts) < 2:
            continue
        sts = sorted(sts)
        diffs, wins, bases = [], [], []
        for a in range(len(sts)):
            for b in range(a + 1, len(sts)):
                A, B = sts[a], sts[b]
                within = 1.0 if vals[(s, A)] & vals[(s, B)] else 0.0
                cands = [t for t in stops_of if t != s and shapes[t]["dim"] == shapes[s]["dim"] and A in stops_of[t] and B in stops_of[t]]
                if not cands:
                    continue
                cands.sort(key=lambda t: (abs(shapes[t]["vertices"] - shapes[s]["vertices"]), t))
                part = cands[:PARTNERS]
                base = np.mean([((1.0 if vals[(s, A)] & vals[(t, B)] else 0.0) + (1.0 if vals[(t, A)] & vals[(s, B)] else 0.0)) / 2 for t in part])
                diffs.append(within - base)
                wins.append(within)
                bases.append(base)
        if diffs:
            sh = shapes[s]
            out.append({"shape": s, "name": sh["name"], "dim": sh["dim"], "regular": bool(sh["regular"]), "vertices": sh["vertices"],
                        "corner_symmetries": sh["largest_constructing_group_order"] / sh["vertices"], "stops": len(sts),
                        "pairs": len(diffs), "within_rate": float(np.mean(wins)), "baseline_rate": float(np.mean(bases)),
                        "lift": float(np.mean(diffs))})
    return out


def tests(rows: list[dict], seed: int = 20261213):
    rng = np.random.default_rng(seed)
    dims = np.array([r["dim"] for r in rows])
    reg = np.array([r["regular"] for r in rows])
    lift = np.array([r["lift"] for r in rows])
    sym = np.array([r["corner_symmetries"] for r in rows])
    n_reg, n_non = int(reg.sum()), int((~reg).sum())
    obs = lift[reg].mean() - lift[~reg].mean() if n_reg and n_non else float("nan")
    rho = spearmanr(sym, lift).statistic if len(rows) > 2 else float("nan")
    ge_d = ge_r = 0
    idx_by_dim = {d: np.flatnonzero(dims == d) for d in set(dims.tolist())}
    for _ in range(PERMS):
        r2 = reg.copy()
        l2 = lift.copy()
        for d, idx in idx_by_dim.items():
            r2[idx] = rng.permutation(reg[idx])
            l2[idx] = rng.permutation(lift[idx])
        if n_reg and n_non and l2.size:
            if lift[r2].mean() - lift[~r2].mean() >= obs - 1e-12:
                ge_d += 1
        if spearmanr(sym, l2).statistic >= rho - 1e-12:
            ge_r += 1
    return {"regular": n_reg, "non_regular": n_non, "mean_lift_regular": float(lift[reg].mean()) if n_reg else None,
            "mean_lift_non_regular": float(lift[~reg].mean()) if n_non else None, "difference": float(obs),
            "p_difference": (ge_d + 1) / (PERMS + 1), "spearman": float(rho), "p_spearman": (ge_r + 1) / (PERMS + 1)}


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    by_name = {r["name"]: k for k, r in shapes.items() if r["name"]}
    stop_of = {}
    for j in (ROOT / "atlas").glob("stop*/judge.py"):
        m = re.search(r'OUT = Path\("data/([^"]+)"\)', j.read_text())
        if m:
            stop_of[m.group(1)] = int(j.parent.name[4:])
    values, tables = collect(shapes, by_name, stop_of, common_only=True)
    rows = lifts(values, shapes)
    main_t = tests(rows)
    print(f"{len(tables)} common tables, {len(rows)} shapes [{time.time() - t0:.0f}s]")
    held1 = main_t["regular"] >= 10 and main_t["non_regular"] >= 10 and main_t["difference"] > 0 and main_t["p_difference"] < 0.05
    held2 = main_t["regular"] >= 10 and main_t["non_regular"] >= 10 and main_t["spearman"] > 0 and main_t["p_spearman"] < 0.05
    # read: non-whole values only; the raw comparison over every table; which stop pairs share numbers
    rows_nw = lifts(values, shapes, whole_ok=False)
    nw = tests(rows_nw) if rows_nw else None
    values_all, tables_all = collect(shapes, by_name, stop_of, common_only=False)
    rows_all = lifts(values_all, shapes)
    raw = {}
    for kind in (True, False):
        sel = [r for r in rows_all if r["regular"] == kind]
        raw["regular" if kind else "non_regular"] = {"shapes": len(sel), "mean_stops": float(np.mean([r["stops"] for r in sel])) if sel else None,
                                                    "mean_within_rate": float(np.mean([r["within_rate"] for r in sel])) if sel else None,
                                                    "mean_lift": float(np.mean([r["lift"] for r in sel])) if sel else None}
    pair_counts = Counter()
    by_shape = defaultdict(list)
    for (s, A) in values:
        by_shape[s].append(A)
    for s, sts in by_shape.items():
        sts.sort()
        for i in range(len(sts)):
            for j in range(i + 1, len(sts)):
                if values[(s, sts[i])] & values[(s, sts[j])]:
                    pair_counts[(sts[i], sts[j], "regular" if shapes[s]["regular"] else "non-regular")] += 1
    pq.write_table(pa.Table.from_pylist(rows), OUT / "sharing_shapes.parquet")
    checks = [{"check": "C1", "statement": "regular shapes' mean lift exceeds non-regular shapes' (permutation within dimension, p < 0.05)",
               "held": held1, **{k: main_t[k] for k in ("regular", "non_regular", "mean_lift_regular", "mean_lift_non_regular", "difference", "p_difference")}},
              {"check": "C2", "statement": "lift rises with the symmetries fixing a corner (Spearman > 0, p < 0.05)",
               "held": held2, "spearman": main_t["spearman"], "p_spearman": main_t["p_spearman"]}]
    read = {"tables": [list(t[:4]) + [t[4]] for t in tables], "non_whole_only": nw, "raw_every_table": raw,
            "shared_by_stop_pair": {f"{a}-{b} {k}": n for (a, b, k), n in sorted(pair_counts.items())}}
    (OUT / "sharing_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": read}, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in c.items() if k not in ("check", "statement", "held")})
    print("non-whole only:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in (nw or {}).items()})
    print("raw, every table:", raw)
    print("shared by stop pair:", dict(sorted(pair_counts.items(), key=lambda kv: -kv[1])[:16]))
    print(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
