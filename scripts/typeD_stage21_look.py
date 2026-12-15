"""Type D, stage 21, the look (docs/symmetry/typeD-21-predictions.md): exchanging the tableaux, T = (T'; T'') -> T* = (T''; T'),
on every bitableau with n <= 7 (capped on purpose; n >= 8 is scripts/typeD_stage21.py). Checks (i) L(T*) = nu - L(T) and
(ii) deg(T*) = deg(T) + 2|L(T)| - n, with stage 19's level L and degree.
Writes data/symmetry/typeD21_look.json.
Run: .venv/bin/python scripts/typeD_stage21_look.py
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder3_data import charge  # noqa: E402
from typeD_stage14 import partitions  # noqa: E402
from typeD_stage19 import N_of  # noqa: E402
from typeD_stage19_look import bitableaux, heads, n_of, xi_jd  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "data/symmetry"
NMAX_LOOK = 7


def degree_level(nu, be, w1, w2):
    w = w1 + w2
    deg = sum(be) + 2 * (n_of(nu) - charge(w))
    lev = [0] * len(nu)
    for j in heads(nu):
        Nj = sum(1 for a in w1 if a == 1) if j == 0 else N_of(list(w), len(w1), j)
        lev = [max(p, q) for p, q in zip(lev, xi_jd(nu, j, nu[j] - Nj))]
    return deg, tuple(lev)


def main() -> None:
    tally = Counter()
    for n in range(3, NMAX_LOOK + 1):
        for nu in partitions(n):
            for al, be, w1, w2, a in bitableaux(nu):
                d, lev = degree_level(nu, be, w1, w2)
                d2, lev2 = degree_level(nu, al, w2, w1)
                tally["copies"] += 1
                tally["level_complement"] += lev2 == tuple(p - q for p, q in zip(nu, lev))
                tally["degree_shift"] += d2 - d == 2 * sum(lev) - n
    out = dict(tally)
    (OUT / "typeD21_look.json").write_text(json.dumps({"range": f"3 <= n <= {NMAX_LOOK}", **out}, indent=1))
    print(out)


if __name__ == "__main__":
    main()
