"""Where the extra shuffles go: checks T1-T4 of docs/pascal/trading-predictions.md.

Every corner of every n-cube, n <= 20, p in {2, 3, 5, 7}. Shuffled and mixed nodes from canonical forms of the subtrees,
as in scripts/forests_data.py. Writes data/pascal/trading_layers.parquet and trading_checks.json. Single process.
Run: uv run python scripts/trading_data.py
"""

from __future__ import annotations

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
from carries_data import carries  # noqa: E402
from forests_data import carry_heights, forest  # noqa: E402

OUT = ROOT / "data/pascal"
PRIMES = [2, 3, 5, 7]
NMAX = 20


def tree_levels(bits: np.ndarray, start: int, h: int, p: int):
    """Per level L = 1..h of one tree: shuffled and mixed flags, shape (corners, nodes at L)."""
    N = bits.shape[0]
    codes = bits[:, start:start + p ** h].astype(np.int64)
    w = bits[:, start:start + p ** h].astype(np.int32)
    shuffled, mixed, size = {}, {}, 1
    for L in range(1, h + 1):
        ch = codes.reshape(N, -1, p)
        shuffled[L] = ~np.all(ch == ch[:, :, :1], axis=2)
        B = int(codes.max()) + 1
        keys = None
        for r in range(p):
            rolled = np.roll(ch, -r, axis=2)
            kr = np.zeros(ch.shape[:2], np.int64)
            for j in range(p):
                kr = kr * B + rolled[:, :, j]
            keys = kr if keys is None else np.minimum(keys, kr)
        _, inv = np.unique(keys, return_inverse=True)
        codes = inv.reshape(keys.shape).astype(np.int64)
        w = w.reshape(N, -1, p).sum(axis=2)
        size *= p
        mixed[L] = (w > 0) & (w < size)
    return shuffled, mixed


def main() -> None:
    t0 = time.time()
    fails = {k: [] for k in ("T1", "T2", "T3", "T4")}
    cases = Counter()
    rows = {k: [] for k in ("p", "n", "k", "carries", "carry_heights", "skipping_corners", "skipped_heights",
                            "fewest_shuffles_when_skipping", "extra_over_carries", "depth_below_skipped_level")}
    for p in PRIMES:
        for n in range(1, NMAX + 1):
            N = 1 << n
            x = np.arange(N, dtype=np.uint32)
            bits = ((x[:, None] >> np.arange(n, dtype=np.uint32)) & 1).astype(np.int8)
            trees = forest(n, p)
            H = max(h for _, h in trees)
            levels = [(h, *tree_levels(bits, s, h, p)) for s, h in trees]
            sh_at = np.zeros((N, H + 1), np.int32)
            mx_at = np.zeros((N, H + 1), np.int32)
            for h, shf, mxd in levels:
                for L in range(1, h + 1):
                    sh_at[:, L] += shf[L].sum(axis=1)
                    mx_at[:, L] += mxd[L].sum(axis=1)
            total = sh_at.sum(axis=1)
            pc = np.bitwise_count(x)
            for k in range(n + 1):
                layer = pc == k
                hts = carry_heights(k, n - k, p)
                c = carries(k, n - k, p)
                skipping = np.zeros(N, bool)
                skipped = Counter()
                depth = Counter()
                for hh in hts:
                    # T1: a mixed node at every carry height
                    cases["T1"] += 1
                    if np.any(layer & (mx_at[:, hh] == 0)):
                        fails["T1"].append([p, n, k, hh])
                    skip = layer & (sh_at[:, hh] == 0)
                    skipping |= skip
                    skipped[hh] += int(skip.sum())
                    # T3: height 1 is never skipped
                    if hh == 1:
                        cases["T3"] += 1
                        if skip.any():
                            fails["T3"].append([p, n, k, int(skip.sum())])
                    if not skip.any():
                        continue
                    # T2: an alike mixed node at hh; inside it, shuffles per lower height in multiples of p, at least p
                    has_alike_mixed = np.zeros(N, bool)
                    ok = True
                    for h, shf, mxd in levels:
                        if h < hh:
                            continue
                        am = mxd[hh] & ~shf[hh]
                        has_alike_mixed |= am.any(axis=1)
                        inside_total = np.zeros(am.shape, np.int64)
                        for L in range(1, hh):
                            cnt = shf[L].reshape(N, am.shape[1], -1).sum(axis=2)
                            inside_total += cnt
                            sel = skip[:, None] & am
                            if np.any(cnt[sel] % p != 0):
                                ok = False
                            for v, m in Counter(cnt[sel].tolist()).items():
                                if v:
                                    depth[hh - L] += v * m
                        if np.any(inside_total[skip[:, None] & am] < p):
                            ok = False
                    cases["T2"] += 1
                    if not ok or np.any(skip & ~has_alike_mixed):
                        fails["T2"].append([p, n, k, hh])
                fewest = int(total[skipping].min()) if skipping.any() else None
                if skipping.any():
                    cases["T4"] += 1
                    if fewest != c + p - 1:
                        fails["T4"].append([p, n, k, c, fewest])
                extra = Counter((total[skipping] - c).tolist())
                for key, v in (("p", p), ("n", n), ("k", k), ("carries", c), ("carry_heights", json.dumps(hts)),
                               ("skipping_corners", int(skipping.sum())), ("skipped_heights", json.dumps(sorted(skipped.items()))),
                               ("fewest_shuffles_when_skipping", fewest), ("extra_over_carries", json.dumps(sorted(extra.items()))),
                               ("depth_below_skipped_level", json.dumps(sorted(depth.items())))):
                    rows[key].append(v)
            print(f"  p={p} n={n} [{time.time() - t0:.0f}s]")
    # T3's consequence for this range: no skipping at all for 5 and 7
    cases["T3"] += 1
    by_p = Counter()
    for pp, s in zip(rows["p"], rows["skipping_corners"]):
        by_p[pp] += s
    if by_p[5] or by_p[7]:
        fails["T3"].append(["skipping for 5 or 7", by_p[5], by_p[7]])
    pq.write_table(pa.table(rows), OUT / "trading_layers.parquet", compression="zstd")
    statements = {"T1": "in a layer with a carry at height h, every corner has a mixed node at height h",
                  "T2": "a corner skipping carry height h has a mixed alike node there; inside it, shuffles per lower height are multiples of p, at least p",
                  "T3": "height 1 is never skipped; so no skipping for p = 5, 7 in cubes to n = 20",
                  "T4": "fewest shuffles among skipping corners = carries + p - 1 (less sure)"}
    checks = [{"check": k, "statement": v, "cases_checked": cases[k], "held": cases[k] > 0 and not fails[k],
               "failures": fails[k][:12], "failure_count": len(fails[k])} for k, v in statements.items()]
    read = {"skipping_corners_by_prime": dict(by_p)}
    (OUT / "trading_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": read}, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failure_count"], c["failures"][:6])
    print(read, f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
