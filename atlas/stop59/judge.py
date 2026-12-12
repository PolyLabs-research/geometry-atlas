"""Stop 59 judge: every prediction of docs/stop-59-predictions.md against data/collection/."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/collection")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-59.json"))
    log = json.load(open(OUT / "build_log.json"))

    L = load("ledger")
    bad = [r["stop"] for r in L if not (r["predictions_before_build"] and r["expected_in_same_commit"])]
    judge("C1", len(L) == 58 and not bad, f"predictions committed before the build code and with the expected numbers on {58 - len(bad)} of 58" + (f"; not: {bad}" if bad else ""), len(L))

    R = load("judge_reruns")
    bad = [r["stop"] for r in R if not (r["exit_code"] == 0 and r["same_bytes"] and r["same_verdicts"])]
    judge("C2", len(R) == 58 and not bad, f"58 judges re-run: verdicts the same on {sum(r['same_verdicts'] for r in R)}, files byte for byte on {sum(r['same_bytes'] for r in R)}", len(R))

    S = load("source_rows")
    nums = sorted(r["row"] for r in S)
    c = Counter(r["verdict"] for r in S)
    e = exp["C3"]
    ok = nums == list(range(1, e["items"] + 1)) and c["CONFIRMED"] == e["confirmed"] and c["PARTLY"] == e["partly"] and c["NOT FOUND"] == e["not_found"] and c["OTHER"] == 0 \
        and log["imprecision_numbers"] == list(range(1, e["imprecisions"] + 1))
    judge("C3", ok, f"{len(S)} rows (numbers {nums[0]} to {nums[-1]}, {len(set(nums))} distinct); {dict(c)}; imprecisions {log['imprecision_numbers'][0]} to {log['imprecision_numbers'][-1]} ({len(log['imprecision_numbers'])})", len(S))

    J = load("joins")
    earlier = {s: [r["names"] for r in J if r["stop"] == s and r["earlier"]] for s in range(2, 59)}
    later = [(r["stop"], r["names"]) for r in J if not r["earlier"]]
    named = Counter(r["names"] for r in J)
    top = named.most_common(3)
    ok = all(earlier[s] for s in earlier) and not later and top[0][0] == exp["C4"]["most_named"] and (len(top) < 2 or top[0][1] > top[1][1])
    judge("C4", ok, f"stops without an earlier join: {[s for s in earlier if not earlier[s]]}; later names: {later[:8]}{'...' if len(later) > 8 else ''} ({len(later)}); most named {top}", len(J))

    C = load("catalogue")
    ok = all(r["opened"] and r["rows"] >= 1 for r in C) and not log["judge_folders_without_readme"]
    judge("C5", ok, f"{len(C)} tables, {sum(r['rows'] for r in C):,} rows; empty or unreadable {[r['path'] for r in C if not (r['opened'] and r['rows'] >= 1)]}; folders without README {log['judge_folders_without_readme']}", len(C))

    def share(lo, hi):
        rows = [r for r in S if json.loads(r["stops"]) and all(lo <= s <= hi for s in json.loads(r["stops"]))]
        return sum(r["verdict"] == "NOT FOUND" for r in rows) / len(rows), len(rows)
    (ea, en), (la, ln) = share(*exp["C6"]["early"]), share(*exp["C6"]["late"])
    judge("C6", la > ea, f"NOT FOUND share: stops 1-20 {ea:.3f} of {en} rows, stops 41-58 {la:.3f} of {ln} rows", en + ln)

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
