# Stop 59: general and overarching topics; collections. Predictions

Written 2026-12-12 before any stop-59 code existed. Expected numbers: data/expected/stop-59.json. This stop is about the atlas
itself as a collection: its record of predictions, verdicts, sources and joins. The predictions are claims about the
repository that the build checks from git history, by re-running every judge, and by reading the documents. Read before
writing: the list of stops with judges (all 58), the header of docs/sources.md (1,146 items: 645 confirmed, 242 partly, 259 not
found; 48 imprecisions), and the fact that 54 reports have a "Joins to earlier stops" section and 4 do not.

## What will be built

1. A ledger of every stop: its commits (predictions, build), its verdicts, its report's result line.
2. A re-run of all 58 judges on the committed data.
3. A parse of docs/sources.md: every row, every verdict, every imprecision.
4. A join graph: which earlier stops each report names.
5. A catalogue of every table under data/.

## Predictions

- C1. Pre-registration: for every stop 1 to 58, the first commit that adds docs/stop-NN-predictions.md comes strictly before
  the first commit that adds atlas/stopNN/build.py, and the same commit adds data/expected/stop-NN.json.
- C2. Reproducibility: re-running every stop's judge on the committed data gives, for every prediction, the committed
  verdict (held or failed); and every one of the 58 judge.json files comes out byte for byte the same.
- C3. The source record: its table rows are numbered 1 to 1,146 without a gap or repeat; by their verdict's first words
  they split 645 CONFIRMED, 242 PARTLY, 259 NOT FOUND, as the header says; the imprecisions are numbered 1 to 48.
- C4. Joins: every report of stops 2 to 58 names at least one earlier stop ("stop N", N smaller); no report names a
  later stop; and stop 1 is named by more reports than any other stop.
- C5. The catalogue: every Parquet file under data/ (outside data/sources) opens and has at least one row, and every data
  folder holding a judge.json also holds a README.md.
- C6. Calibration of my memory: in the source record, the share of rows NOT FOUND is larger for stops 41 to 58 than for
  stops 1 to 20 (later stops lean more on my own derivations and less on looked-up facts).

## Borrowed ideas

Pre-registration; reproducible builds; the philosophy of mathematics as practice (what a checkable claim is).

## What would count as a failure

Any of the above not reproduced. A check on no rows fails.
