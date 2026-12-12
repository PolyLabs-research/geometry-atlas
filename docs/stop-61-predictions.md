# Stop 61: mathematics education. Predictions

Written 2026-12-12 before any stop-61 code existed. Expected numbers: data/expected/stop-61.json. Read before writing:
stop 59's join graph (277 references from reports 1 to 58 to earlier stops; stop 1 named by 52 reports, stop 7 by 18,
stops 5 and 20 by 16; two forward references, 26 to 27 and 28 to 30).

## What will be built

1. The prerequisite graph of the atlas: stop s depends on every earlier stop its report names (reports 1 to 60, the same
   reading as stop 59, numbers 1 to 60), forward references left out.
2. For each stop: its prerequisites (everything reachable), its distance from stop 1, its depth (longest chain below it).
3. Transitive reuse: for each stop, how many later stops have it among their prerequisites.
4. Readability (Flesch reading ease, syllables counted by vowel groups) of each report's "The pieces, in plain terms"
   section and of the stop's predictions document.

## Predictions

- E1. Every stop from 2 to 60 has stop 1 among its prerequisites (everything rests on the geometry of stop 1).
- E2. Every stop from 2 to 60 is at most 2 references from stop 1, and at least 50 of them name it directly.
- E3. The longest chain of prerequisites (each stop naming the next, earlier one) runs through between 8 and 25 stops.
- E4. After stop 1, the stop that is a prerequisite of the most later stops is stop 5 (combinatorics) or stop 7 (number
  theory and lattices).
- E5. In at least 80% of the reports that have a "The pieces, in plain terms" section, that section reads more easily
  (higher Flesch score) than the same stop's predictions document.

## Borrowed ideas

Prerequisite graphs and topological orders (Kahn); the Flesch reading-ease formula.

## What would count as a failure

Any of the above not reproduced. A check on no rows fails.
