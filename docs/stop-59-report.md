# Stop 59 report: general and overarching topics; collections

2026-12-12. Predictions: docs/stop-59-predictions.md (commit 755afdb, before any code). No amendment.
Verdicts: data/collection/judge.json (earlier judges in data/collection/first_run/). Sources: docs/sources.md section BI (no rows).

## Result

5 of 6 held. C4 FAILED and is kept: every report from stop 2 on names an earlier stop, and stop 1 is named by the most
(52 reports), but two reports also name a later stop: stop 26 ("no chaos (that is stop 27)") and stop 28 ("no
continuum (that is stop 30 and after)"), written when those stops were already planned.

Three slips of mine, all reported (imprecision 49). The source-record check first counted three rows of a separate
comparison table in docs/sources.md (dimensions 6, 7, 8 of Wikipedia's face-count lists) as items, so C3 failed on its
first judge; restricted to the item tables, the record is exactly as predicted. The join parse read "stop 37 and 90
degrees" as naming stop 90; numbers above 58 are now dropped (C4 fails anyway). Re-running the build after that made C5
fail on this stop's own folder, which had a judge.json but not yet its README; written, C5 held. All three judges are
kept in data/collection/first_run/.

| | Prediction | Result |
|---|---|---|
| C1 | Predictions committed before build code, with the expected numbers, for all 58 stops | held (58) |
| C2 | All 58 judges re-run on the committed data: same verdicts, same bytes | held (58) |
| C3 | Source record: rows 1 to 1,146, 645 / 242 / 259; imprecisions 1 to 48 | held after a reported fix of the parse (1,146) |
| C4 | Every report names an earlier stop, none a later one; stop 1 named most | FAILED (277) |
| C5 | Every table opens with rows; every judge folder has a README | held after writing this stop's README (563) |
| C6 | NOT FOUND share larger in stops 41-58 than in 1-20 | held (644) |

What each check is worth. C1 reads git's history: for all 58 stops the predictions commit is an ancestor of, and not the
same as, the build commit. C2 is the strongest: each judge rewrote its file (timestamps checked on two) and all 58 came
out byte for byte as committed, so every verdict in the atlas follows from the committed data and code. C3 checks the
record's bookkeeping, kept by hand-run scripts over 59 sessions of additions, against a parse. C6: 10.9% of the rows of
stops 1 to 20 were not found, 31.1% of those of stops 41 to 58.

## What was built (data/collection/)

- ledger (58), judge_reruns (58), source_rows (1,146), joins (277), catalogue (563 tables, 724,518 rows); build_log.json;
  first_run/.

## The pieces, in plain terms

- Every stop wrote down what it expected before it computed anything, and git shows that order for all 58.
- Running every stop's judge again, from the stored data, gives exactly the same verdicts, character for character.
- The source record's 1,146 items add up as its header says.
- The stops form a web: 277 references back to earlier stops, about five per report; stop 1's polytopes are used by 52
  of the 57 later reports, then stop 7 (lattices and numbers, 18), stops 5 and 20 (16 each).
- Later stops leaned more on my own derivations: three times the share of claims with no source found.

## Joins to earlier stops

- All 58 (their predictions, judges, reports, data and source sections).

## Not predicted, read from the data

- Across all judge files: 407 verdicts, 382 held, 25 failed (amendment verdicts included). The reports' own result
  lines total 380 of 404; they differ from the judge files only for stops 26, 32 and 36, whose reports count the
  predictions as first committed and leave the amendment verdicts out.
- The reports naming the most earlier stops: stop 15 (10), stop 24 (9), stop 11 (8).
- The largest table is stop 1's corner coordinates (444,695 rows).

## Limits

1. The join graph is read from "stop N" in prose; a mention is not always a use.
2. Re-running judges checks verdicts from stored data, not rebuilding the data (builds were not re-run here).
3. The calibration claim (C6) is about the share of rows without a source, not about how many were wrong.

## Reproduce

    uv run python -m atlas.stop59.build   # about 30 seconds; re-runs all 58 judges and restores their committed files
    uv run python -m atlas.stop59.judge
