# Stop 60 report: history and biography

2026-12-12. Predictions: docs/stop-60-predictions.md (commit 35ae6bd, before any code). No amendment.
Verdicts: data/history/judge.json (earlier judges in data/history/first_run/). Sources: docs/sources.md section BJ (no rows).

## Result

5 of 6 held, after three reported fixes of my page reader (imprecision 50). H6 FAILED and is kept: looking people up by
surname alone gives the wrong person often enough that only 84.9% of the resolved pages describe a scientist by my check
(predicted at least 90%). Reading the 11 flagged pages: 9 are the wrong person (Saint Roch for "Roch" of Riemann-Roch,
Johannes Gutenberg for the seismologist Beno Gutenberg, Paul Klee for Victor Klee, Franz Schubert for Hermann Schubert,
Gustav Mahler for Kurt Mahler, Rudolf Ising the animator for Ernst Ising, a sumo wrestler for Terao, the House of Sforza,
and a surname page for Kalman); 2 are real scientists my check missed (Descartes, Batcher). So about 88% of the
resolved people are the intended ones.

The fixes, in order. The first judge (2 of 6) ran on a reader that took the first person listed on surname pages (a
gymnast for Arimoto, a speedway rider for Balinski), read "c. 287 BC" in an infobox as AD 287, and missed Gauss, Euler,
Riemann and Coxeter, whose dates sit on the line after "Born" or in nested brackets. Fixed to read the infobox's "Born"
line and the next two, ISO dates first, BC signed, and surname pages left unresolved. The second judge (5 of 6, H6 at 0.753)
then took the scientist check from the first line saying "is a" anywhere, often a caption; the third (still 0.753) read too
few lines (Einstein's lead comes after 90 lines of infobox). The final check reads the lead sentence that names the
subject, within 300 lines. Every earlier judge and table is kept.

| | Prediction | Result |
|---|---|---|
| H1 | Earliest borrowed person before year 0, latest born after 1950 | held: Archimedes (-287), Maryna Viazovska (1984) |
| H2 | Median birth year between 1800 and 1900 | held: 1878 |
| H3 | The 19th century has the most people | held: 30 of 73 (20th: 24) |
| H4 | Atlas order is not history's order: abs(Spearman) < 0.4 | held: -0.078 over 52 stops |
| H5 | The most borrowed is Euler, Gauss, Cauchy, Coxeter or Riemann | held: Gauss (12 stops), then Euler (10) |
| H6 | At least 90% of resolved pages describe a scientist | FAILED: 0.849 |

What each check is worth. The resolution is the weak point: of 566 distinct capitalised names in the Borrowed sections,
only 73 resolved to a dated page (37 have no page; 456 land on a surname list, a disambiguation or a page without a birth
year), and 9 of the 73 are wrong. H1 to H5 rest on those 73. The 9 wrong ones do not change H1, H4 or H5; they add three
births in the 14th and 15th centuries and a few in the 19th, so H2 and H3 are a little shaded but not decided by them.

## What was built (data/history/)

- mentions (778 name mentions in 58 stops), people (566 names, with page, year, method and the line read), timeline (73
  people, earliest first), stops (52 stops with at least one dated person: median, earliest, latest); build_log.json;
  first_run/ (all earlier judges and tables).

## The pieces, in plain terms

- The atlas borrowed from about 2,300 years of mathematics: from Archimedes and Ptolemy to Viazovska (sphere packing in
  dimension 8, 2016), with most of its debts to people born in the 19th century and the early 20th.
- Gauss is borrowed by more stops than anyone (12), then Euler (10), Weyl (8), Cauchy (7) and Coxeter (6).
- The route through the subject areas did not follow history: early and late stops borrow from people of all periods.
- Looking a mathematician up by surname alone is unreliable: Klee, Schubert and Mahler are better known as artists.

## Joins to earlier stops

- Stops 2 to 59 (their Borrowed sections); stop 59's ledger of stops.

## Not predicted, read from the data

- 24 of the 73 were born in the 20th century and none in the 21st; the latest is Viazovska (1984).
- By median birth year of their dated people, the oldest stops are 38 (geophysics), 40 (calculus of variations) and 46
  (biology), all at 1707 (Euler); the youngest are 22 (quantum theory, 1935), 51 (information theory, 1942.5) and 5
  (combinatorics, 1963; few dated people).

## Limits

1. Names come from my own Borrowed sections, which name people briefly (surnames, possessives); first names were not
   used, so most surnames could not be resolved and some resolved wrongly.
2. Birth year stands for the date of the work; a theorem may come decades later.
3. No source rows: the years are data from the local Wikipedia, kept with the line they came from.

## Reproduce

    uv run python -m atlas.stop60.build   # about 20 seconds of light reads from the local Wikipedia on the 8 TB drive
    uv run python -m atlas.stop60.judge
