"""Stop 61 judge: every prediction of docs/stop-61-predictions.md against data/education/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/education")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-61.json"))
    log = json.load(open(OUT / "build_log.json"))
    S = {r["stop"]: r for r in pq.read_table(OUT / "stops.parquet").to_pylist()}
    rows = [S[k] for k in exp["E1"]["stops"]]
    judge("E1", all(r["has_stop1"] for r in rows), f"stops reaching stop 1: {sum(r['has_stop1'] for r in rows)} of {len(rows)}", len(rows))
    d = [r["steps_to_stop1"] for r in rows]
    judge("E2", all(x is not None and x <= exp["E2"]["max_steps"] for x in d) and sum(1 for x in d if x == 1) >= exp["E2"]["one_step_at_least"],
          f"steps to stop 1: {log['steps_to_stop1_counts']}", len(rows))
    lo, hi = exp["E3"]["longest_chain_between"]
    judge("E3", lo <= log["longest_chain"] <= hi, f"longest chain {log['longest_chain']} stops: {log['longest_chain_path']}", len(S))
    second = log["reuse_top"][1]
    judge("E4", second[0] in exp["E4"]["second_one_of"], f"needed by the most later stops: {log['reuse_top']}", len(S))
    R = pq.read_table(OUT / "readability.parquet").to_pylist()
    easier = sum(1 for r in R if r["plain_flesch"] > r["predictions_flesch"])
    judge("E5", easier >= exp["E5"]["share_at_least"] * len(R), f"plain-terms section easier in {easier} of {len(R)} reports "
          f"(mean Flesch {sum(r['plain_flesch'] for r in R) / len(R):.1f} against {sum(r['predictions_flesch'] for r in R) / len(R):.1f})", len(R))
    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
