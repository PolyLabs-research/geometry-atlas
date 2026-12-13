"""The remaining excess: checks E1-E4 of docs/pascal/excess-predictions.md.

Mahonian rows to n = 60 (exact), primes to 199, rows below each prime. Writes data/pascal/excess_*. Single process.
Run: uv run python scripts/excess_data.py
"""

from __future__ import annotations

import json
import time
from collections import Counter, defaultdict
from math import comb
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/pascal"
NMAX = 60
PMAX = 199
BINS = [(1, 5), (6, 10), (11, 20), (21, 40), (41, 80), (81, 10 ** 6)]


def primes_upto(m: int) -> list[int]:
    return [q for q in range(2, m + 1) if all(q % d for d in range(2, int(q ** 0.5) + 1))]


def bin_of(d: int) -> str:
    for lo, hi in BINS:
        if lo <= d <= hi:
            return f"{lo}-{hi}" if hi < 10 ** 6 else f"{lo}+"
    raise ValueError(d)


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    # Mahonian rows, exact
    M = [[1]]
    for n in range(1, NMAX + 1):
        prev, L = M[-1], comb(n, 2) + 1
        row, acc = [0] * L, 0
        for i in range(L):
            if i < len(prev):
                acc += prev[i]
            if 0 <= i - n < len(prev):
                acc -= prev[i - n]
            row[i] = acc
        M.append(row)
    # Euler's truncated products E_n = prod_{j<=n} (1 - q^j), exact
    E = [[1]]
    for n in range(1, NMAX + 1):
        prev = E[-1]
        row = prev + [0] * n
        for i in range(len(prev)):
            row[i + n] -= prev[i]
        E.append(row)
    ps = primes_upto(PMAX)
    fails = {k: [] for k in ("E1", "E2", "E3", "E4")}
    cases = Counter()
    tally = defaultdict(lambda: {"count": 0, "divisible": 0, "expected": 0.0, "zero_F": 0})
    curve = defaultdict(lambda: {"count": 0, "divisible": 0, "expected": 0.0})
    above = defaultdict(lambda: {"count": 0, "divisible": 0, "expected": 0.0})
    for p in ps:
        for n in range(1, NMAX + 1):
            row, L = M[n], comb(n, 2) + 1
            divisible = [v % p == 0 for v in row]
            ends = [i <= n or i >= L - 1 - n for i in range(L)]
            if n >= p:
                if p >= 5 and n >= 10:
                    for i in range(L):
                        key = (n - p, "ends" if ends[i] else "middle")
                        above[key]["count"] += 1
                        above[key]["divisible"] += divisible[i]
                        above[key]["expected"] += 1 / p
                continue
            d = p - n
            # E1: the exact rule M(n, i) = sum_m F_(i - m p) mod p, and nothing beyond the row's degree
            c = np.array([(-1) ** t * comb(d, t) % p for t in range(d + 1)], dtype=np.int64)
            Fm = np.convolve(np.array([v % p for v in E[n]], dtype=np.int64), c) % p
            top = len(Fm) + p
            G = np.zeros(top, dtype=np.int64)
            for m in range(0, top // p + 1):
                seg = Fm[: max(0, top - m * p)]
                G[m * p: m * p + len(seg)] += seg
            G %= p
            cases["E1"] += 1
            if not (all(int(G[i]) == row[i] % p for i in range(L)) and not np.any(G[L:])):
                fails["E1"].append([p, n])
            if not (17 <= p and n >= 10):
                continue
            # exact F_i for the ends (i <= n): (1 - q)^d times Euler's coefficients
            Fexact = [sum((-1) ** t * comb(d, t) * E[n][i - t] for t in range(0, min(d, i) + 1)) for i in range(n + 1)]
            b = bin_of(d)
            for i in range(L):
                region = "ends" if ends[i] else "middle"
                tt = tally[(b, region)]
                tt["count"] += 1
                tt["divisible"] += divisible[i]
                tt["expected"] += 1 / p
                if region == "ends":
                    j = i if i <= n else L - 1 - i            # rows are palindromes
                    if Fexact[j] == 0:
                        tt["zero_F"] += 1
                cv = curve[(d, region)]
                cv["count"] += 1
                cv["divisible"] += divisible[i]
                cv["expected"] += 1 / p
        if p % 50 < 2 or p == ps[-1]:
            print(f"  p={p} [{time.time() - t0:.0f}s]")

    def ratio(x):
        return x["divisible"] / x["expected"] if x["expected"] else None

    bins = []
    for (b, region), x in sorted(tally.items()):
        r = ratio(x)
        z = x["zero_F"]
        p_mean = x["count"] / x["expected"] if x["expected"] else None
        excess = x["divisible"] - x["expected"]
        zero_share = (z * (1 - 1 / p_mean) / excess) if (region == "ends" and excess > 0 and p_mean) else None
        bins.append({"bin": b, "region": region, "entries": x["count"], "divisible": x["divisible"], "expected": round(x["expected"], 2),
                     "share_times_p": r, "zero_F": z if region == "ends" else None, "share_of_excess_from_zero_F": zero_share})
    for row in bins:
        if row["region"] == "middle":
            cases["E2"] += 1
            if not (0.8 <= row["share_times_p"] <= 1.25):
                fails["E2"].append([row["bin"], round(row["share_times_p"], 3)])
        else:
            if row["bin"] in ("1-5", "6-10"):
                cases["E3"] += 1
                if not row["share_times_p"] > 2:
                    fails["E3"].append([row["bin"], round(row["share_times_p"], 3)])
                cases["E4"] += 1
                if not (row["share_of_excess_from_zero_F"] is not None and row["share_of_excess_from_zero_F"] >= 0.7):
                    fails["E4"].append([row["bin"], row["share_of_excess_from_zero_F"]])
            if row["bin"] in ("41-80", "81+"):
                cases["E3"] += 1
                if not (0.6 <= row["share_times_p"] <= 1.5):
                    fails["E3"].append([row["bin"], round(row["share_times_p"], 3)])
    pq.write_table(pa.Table.from_pylist(bins), OUT / "excess_bins.parquet")
    pq.write_table(pa.Table.from_pylist([{"distance": d, "region": rg, **v, "share_times_p": ratio(v)} for (d, rg), v in sorted(curve.items())]),
                   OUT / "excess_curve.parquet")
    pq.write_table(pa.Table.from_pylist([{"rows_above_p": d, "region": rg, **v, "share_times_p": ratio(v)} for (d, rg), v in sorted(above.items())]),
                   OUT / "excess_above.parquet")

    # read: the earlier M7 range (rows 10-40) for p = 29..41, split by region and zero F
    m7 = {}
    for p in (29, 31, 37, 41):
        tot = {"ends": [0, 0, 0.0, 0], "middle": [0, 0, 0.0, 0]}
        for n in range(10, 41):
            row, L = M[n], comb(n, 2) + 1
            for i in range(L):
                rg = "ends" if (i <= n or i >= L - 1 - n) else "middle"
                t = tot[rg]
                t[0] += 1
                t[1] += row[i] % p == 0
                t[2] += 1 / p
        allx = sum(t[1] for t in tot.values()) - sum(t[2] for t in tot.values())
        grp = defaultdict(lambda: [0, 0.0])
        for n in range(10, 41):
            g = "at or above p" if n >= p else ("within 5 below p" if p - n <= 5 else "further below p")
            for v in M[n]:
                grp[g][0] += v % p == 0
                grp[g][1] += 1 / p
        m7[p] = {"excess_entries": round(allx, 1), "excess_in_ends": round(tot["ends"][1] - tot["ends"][2], 1),
                 "excess_in_middle": round(tot["middle"][1] - tot["middle"][2], 1),
                 "share_times_p_ends": round(tot["ends"][1] / tot["ends"][2], 2), "share_times_p_middle": round(tot["middle"][1] / tot["middle"][2], 2),
                 "excess_by_rows": {g: round(x[0] - x[1], 1) for g, x in grp.items()}}
    # Amendment 1: bands from the row ends inward, distance 1-5; whole-number folded values
    for k in ("X1", "X2"):
        fails[k] = []
    band = defaultdict(lambda: {"count": 0, "divisible": 0, "expected": 0.0, "zero_G": 0})
    for p in ps:
        if p < 17:
            continue
        for n in range(10, min(NMAX, p - 1) + 1):
            d = p - n
            if not 1 <= d <= 5:
                continue
            row, L = M[n], comb(n, 2) + 1
            F = [0] * (len(E[n]) + d)
            for t in range(d + 1):
                ct = (-1) ** t * comb(d, t)
                for j, v in enumerate(E[n]):
                    if v:
                        F[j + t] += ct * v
            G = [sum(F[i - m * p] for m in range(i // p + 1) if i - m * p < len(F)) for i in range(L)]
            for i in range(L):
                j = min(i, L - 1 - i)
                b = j // n
                x = band[b]
                x["count"] += 1
                x["divisible"] += row[i] % p == 0
                x["expected"] += 1 / p
                x["zero_G"] += G[i] == 0
    bands = []
    for b in sorted(band):
        x = band[b]
        r = ratio(x)
        pm = x["count"] / x["expected"]
        exc = x["divisible"] - x["expected"]
        bands.append({"band": b, "entries": x["count"], "divisible": x["divisible"], "share_times_p": r, "zero_G": x["zero_G"],
                      "share_of_excess_from_zero_G": (x["zero_G"] * (1 - 1 / pm) / exc) if exc > 0 else None})
    seq = [bb["share_times_p"] for bb in bands if bb["band"] <= 4]
    cases["X1"] += 1
    if any(seq[i + 1] > seq[i] for i in range(len(seq) - 1)) or any(bb["share_times_p"] >= 1.5 for bb in bands if bb["band"] >= 8 and bb["entries"] >= 1000):
        fails["X1"].append([[bb["band"], round(bb["share_times_p"], 2), bb["entries"]] for bb in bands])
    for bb in bands:
        if bb["band"] <= 3:
            cases["X2"] += 1
            if not (bb["share_of_excess_from_zero_G"] is not None and bb["share_of_excess_from_zero_G"] >= 0.7):
                fails["X2"].append([bb["band"], bb["share_of_excess_from_zero_G"]])
    pq.write_table(pa.Table.from_pylist(bands), OUT / "excess_bands.parquet")

    statements = {"E1": "for n < p: M(n,i) = sum_m F_(i-mp) mod p, F = (1-q)^(p-n) prod_{j<=n}(1-q^j); zero beyond the row",
                  "E2": "middle of the rows: share x p in [0.8, 1.25] in every distance bin",
                  "E3": "ends: share x p above 2 at distances 1-10; within [0.6, 1.5] at 41 and more (less sure)",
                  "E4": "at distances 1-10, at least 70% of the ends' excess is entries with F_i = 0 as a whole number (less sure)",
                  "X1": "amendment 1: at distance 1-5, share x p does not rise from band 0 to 4, below 1.5 from band 8 (less sure)",
                  "X2": "amendment 1: in bands 0-3 at distance 1-5, at least 70% of the excess has the folded G_i = 0 exactly (less sure)"}
    checks = [{"check": k, "statement": v, "cases_checked": cases[k], "held": cases[k] > 0 and not fails[k],
               "failures": fails[k][:12], "failure_count": len(fails[k])} for k, v in statements.items()]
    (OUT / "excess_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": {"bins": bins, "m7_rows_10_40": m7, "bands_distance_1_5": bands}}, indent=1))
    for bb in bands:
        print(f"  band {bb['band']:2d} entries {bb['entries']:6d} share x p {bb['share_times_p']:.2f} zero-G share of excess {bb['share_of_excess_from_zero_G']}")
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:6])
    for row in bins:
        print(f"  {row['bin']:>6} {row['region']:6} entries {row['entries']:6d} share x p {row['share_times_p']:.2f}"
              + (f"  zero-F share of excess {row['share_of_excess_from_zero_F']:.2f}" if row['share_of_excess_from_zero_F'] is not None else ""))
    print(json.dumps(m7, indent=0))
    print(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
