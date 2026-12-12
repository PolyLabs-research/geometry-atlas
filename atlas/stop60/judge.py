"""Stop 60 judge: every prediction of docs/stop-60-predictions.md against data/history/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/history")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-60.json"))
    log = json.load(open(OUT / "build_log.json"))
    T = pq.read_table(OUT / "timeline.parquet").to_pylist()
    n = len(T)
    judge("H1", log["earliest_birth"] < exp["H1"]["earliest_before"] and log["latest_birth"] > exp["H1"]["latest_after"],
          f"earliest {log['earliest']} ({log['earliest_birth']}), latest {log['latest']} ({log['latest_birth']})", n)
    lo, hi = exp["H2"]["median_between"]
    judge("H2", lo <= log["median_birth"] <= hi, f"median birth year {log['median_birth']}", n)
    cent = {int(k): v for k, v in log["centuries"].items()}
    judge("H3", max(cent, key=cent.get) == 1801, f"by century {cent}", n)
    S = pq.read_table(OUT / "stops.parquet").to_pylist()
    judge("H4", abs(log["spearman"]) < exp["H4"]["abs_spearman_below"], f"Spearman {log['spearman']:.3f} over {len(S)} stops", len(S))
    top = log["most_borrowed"]
    judge("H5", any(name in top[0][0] for name in exp["H5"]["most_borrowed_one_of"]) and (len(top) < 2 or top[0][1] > top[1][1]), f"most borrowed {top[:5]}", n)
    judge("H6", log["scientist_share"] >= exp["H6"]["share_scientists_at_least"], f"share of resolved pages calling their subject a scientist: {log['scientist_share']:.3f}", n)
    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
