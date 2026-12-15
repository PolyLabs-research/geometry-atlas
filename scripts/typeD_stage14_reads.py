"""Type D, stage 14: reads run after the registered checks (not registered; docs/symmetry/typeD-14-report.md).

From the Moebius sums g(xi) of exotic rows (every nu with 3 <= n <= 10; levels assume the lattice law):
R1': which nu repeat a label in the bottom, against the number of rows.
R3': for the repeated labels, how many distinct levels their copies take, and the smallest cases with incomparable levels.
R4: for nu = (a, 1, 1), whether the copies of every repeated label have distinct levels, how many copies there are, and whether
    the two levels differ by exactly one singleton column (same size-3 column, lambda'_1 - lambda'_2 one apart).
Writes data/symmetry/typeD14_reads.json.
Run: .venv/bin/python scripts/typeD_stage14_reads.py
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import typeD_stage14 as s14  # noqa: E402

OUT = s14.OUT


def x3x1(name):
    lam = name.split("|")[0]
    lam = [int(t) for t in lam.split(",")] if lam else []
    lam += [0] * (3 - len(lam))
    return (lam[1], lam[0] - lam[1])


def main() -> None:
    tables, _ = s14.load_tables()
    rows_vs_repeats = Counter()
    exceptions = []
    distinct_levels = Counter()
    one_level = copies_hist = 0
    non_chain = []
    a11 = {"nu": 0, "repeated": 0, "all_distinct": 0, "multiplicities": [], "one_singleton_apart": 0}
    for n in range(3, 11):
        T = tables[n]
        for nu in s14.partitions(n):
            X, g = s14.g_all(nu, T)
            bottom = T.row(((), nu))
            rep = any(c >= 2 for c in bottom.values())
            rows_vs_repeats[(min(len(nu), 3), rep)] += 1
            if (len(nu) >= 3) != rep:
                exceptions.append(",".join(map(str, nu)))
            if not rep:
                continue
            reps = s14.levels_of_repeats(nu, g, bottom)
            is_a11 = len(nu) == 3 and nu[1] == nu[2] == 1
            if is_a11:
                a11["nu"] += 1
            for r in reps:
                k = len(r["levels"])
                distinct_levels[k] += 1
                copies_hist += r["m"]
                if k == 1:
                    one_level += 1
                if not r["chain"] and len(non_chain) < 8:
                    non_chain.append({"nu": ",".join(map(str, nu)), **r})
                if is_a11:
                    a11["repeated"] += 1
                    a11["all_distinct"] += int(r["distinct"])
                    if r["m"] not in a11["multiplicities"]:
                        a11["multiplicities"].append(r["m"])
                    cs = [x3x1(k) for k in r["levels"]]
                    if len(cs) == 2 and cs[0][0] == cs[1][0] and abs(cs[0][1] - cs[1][1]) == 1:
                        a11["one_singleton_apart"] += 1
    out = {"rows_vs_repeats": {f"{'>=3' if k[0] == 3 else k[0]} rows, repeats={k[1]}": v for k, v in sorted(rows_vs_repeats.items())},
           "exceptions_to_three_rows_iff_repeats": exceptions,
           "distinct_levels_per_repeated_label": dict(sorted(distinct_levels.items())),
           "all_copies_at_one_level": one_level,
           "smallest_non_chain": sorted(non_chain, key=lambda r: (sum(map(int, r["nu"].split(","))), r["degree"]))[:4],
           "a11": a11}
    (OUT / "typeD14_reads.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
