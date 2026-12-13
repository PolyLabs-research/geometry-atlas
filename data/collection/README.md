# data/collection

Built by `atlas.stop59.build`: the atlas itself as a collection.

- ledger.parquet: stop, predictions_commit, build_commit, predictions_before_build, expected_in_same_commit, judge_json, verdicts, held, failed,
  report_held, report_of (the first "N of M" in the report's Result section).
- judge_reruns.parquet (every judge re-run on the committed data, then the committed judge.json restored): stop, exit_code, same_bytes, same_verdicts, seconds.
- source_rows.parquet (rows of the item tables of docs/sources.md): row, columns, verdict, stops (JSON, from the header's "rows a to b cover" lines).
- joins.parquet (stops named in each report, numbers 1 to 58 only): stop, names, earlier.
- catalogue.parquet (every Parquet file under data/ outside data/sources): path, rows, columns, opened.
- first_run/: the first two judges and the first run's broader parses (kept, superseded; see the report).
- reruns/: a judge's re-run output, only if it differed from the committed one (none so far).
- build_log.json (imprecision numbers, the source header, judge folders without a README), judge.json.
- 2026-12-13: the history was rewritten before publication, which changed every commit hash. The two commit columns of
  ledger.parquet were mapped to the new hashes (the same commits; recomputing them from the new history gave no
  difference). Nothing else in this folder changed.
