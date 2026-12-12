# data/education

Built by `atlas.stop61.build` from the reports docs/stop-01-report.md to docs/stop-60-report.md.

- prerequisite_edges.parquet: stop, names (an earlier stop named in its report; forward references left out).
- stops.parquet: stop, names_earlier, prerequisites (everything reachable), has_stop1, steps_to_stop1, longest_chain, chain (JSON), later_stops_needing_it.
- readability.parquet: stop, plain_flesch, plain_words, plain_sentences (the report's "The pieces, in plain terms" section), predictions_flesch,
  predictions_words, predictions_sentences (the stop's predictions document).
- build_log.json (forward references, longest chain, reuse ranking, steps to stop 1), judge.json.
