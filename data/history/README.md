# data/history

Built by `atlas.stop60.build` from the Borrowed sections of docs/stop-NN-predictions.md and the local Wikipedia copy.

- mentions.parquet: stop, name (capitalised word from the stop's Borrowed section; each once per stop).
- people.parquet: name, page (Wikipedia title the name leads to), birth (negative = BC), how (infobox, lead, no page, surname list or disambiguation,
  no birth year), scientist (the lead sentence names a scientific occupation), stops (JSON), stop_count, lead (the line the year came from).
- timeline.parquet (people with a birth year, merged by page, earliest first): page, birth, names, stops, stop_count, scientist.
- stops.parquet: stop, people, median_birth, earliest, latest.
- first_run/: the three earlier judges and their tables, made with the reader before each fix (kept, superseded).
- build_log.json (counts, span, median, centuries, Spearman, most borrowed, scientist share), judge.json.
