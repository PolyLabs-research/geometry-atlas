# Stop 61 report: mathematics education

2026-12-12. Predictions: docs/stop-61-predictions.md (commit e66d46b, before any code). No amendment.
Verdicts: data/education/judge.json. Sources: docs/sources.md rows 1147 to 1148.

## Result

2 of 5 held, on the first build. Three predictions about the atlas's own structure missed (imprecision 51):
- E3: the longest chain of prerequisites runs through 28 of the 60 stops (60, 59, 58, 50, 49, 44, 35, 33, 32, 31, 30, 29,
  22, 21, 16, 15, 14, 13, 12, 11, 9, 8, 7, 6, 4, 3, 2, 1), not at most 25.
- E4: counted through chains, the earliest stops are needed most: stop 2 by 58 of the 59 later stops, stop 3 by 57, stops
  4 and 5 by 55, stop 7 by 53. I had predicted stop 5 or 7 second, thinking of direct references (where 7 is second).
- E5: the "pieces, in plain terms" sections read more easily than the same stops' predictions documents in 36 of 49
  reports (73%, against at least 80%); on average only slightly (Flesch 61.9 against 59.2).

| | Prediction | Result |
|---|---|---|
| E1 | Every stop 2 to 60 has stop 1 among its prerequisites | held (59 of 59) |
| E2 | Every stop at most 2 references from stop 1, at least 50 directly | held (53 directly, 6 in two) |
| E3 | The longest prerequisite chain has 8 to 25 stops | FAILED (28) |
| E4 | After stop 1, the stop most needed by later ones is 5 or 7 | FAILED (stop 2, 58) |
| E5 | Plain-terms sections read more easily in at least 80% of reports | FAILED (73%) |

What each check is worth. E1 and E2 are reachability in a graph of 294 references read from the reports (the same reading
as stop 59, now through report 60). E3 and E4 depend on that reading: a report that names many earlier stops in passing
makes chains long and early stops widely needed, so they describe the atlas's writing as much as its mathematics. E5 rests
on an approximate syllable count; the gap it measures is small.

## What was built (data/education/)

- prerequisite_edges (294), stops (60: prerequisites, steps to stop 1, longest chain, later stops needing it), readability
  (49 reports with a plain-terms section; stops 1 to 10 and 12 have none); build_log.json.

## The pieces, in plain terms

- Read as a course, the atlas has one entrance: every stop leads back to stop 1's shapes, 53 of them in one step.
- It is not a ladder but a web: a learner who wanted to follow every reference back could be sent through 28 stops in a
  row, and almost everything depends on almost all of the first ten stops.
- The late stops are leaves: no later stop needs stops 46, 47, 48, 51, 52, 53, 55, 56 or 57.
- The plain-language sections are only a little easier to read by the Flesch measure; their sentences are short but their
  words (polytope names, theorems) are long.

## Joins to earlier stops

- Every stop's report (1 to 60); stop 59's join graph extended by reports 59 and 60.

## Not predicted, read from the data

- The six stops two steps from stop 1: 4, 6, 7, 9, 16 and 60.
- Stop 54 (harmonic analysis on Euclidean spaces) has the fewest prerequisites of the later stops: 7.
- Among stops 40 to 58, only stop 41 (control, 14 later stops) and stop 44 (probability, 9) are needed widely.

## Limits

1. A reference in a report is not always a prerequisite; the graph is a reading of prose.
2. Flesch's formula was made for English prose, not mathematics; syllables are counted by vowel groups.

## Reproduce

    uv run python -m atlas.stop61.build   # under a second
    uv run python -m atlas.stop61.judge
