"""Type D, stage 17: reads after the registered run (not registered; docs/symmetry/typeD-17-report.md).

R1: every failure of min(m, R) for n <= 5, in full. R2: shortfall sizes, and failures by the number of long D-type columns, n <= 10.
R3: the hooks where min(m, R) holds. R4: failures with m = 1 against m >= 2.
Writes data/symmetry/typeD17_reads.json.
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import typeD_stage17 as s  # noqa: E402
from typeD_stage3 import candidates  # noqa: E402


def main() -> None:
    tables, _ = s.s14.load_tables()
    COL = s.column_chars(tables)
    cache = {}

    def H(c, which, r):
        if (c, which, r) not in cache:
            cache[(c, which, r)] = s.h(r, COL[c][which])
        return cache[(c, which, r)]

    small, short, by_dlong, by_m, hooks_ok = [], Counter(), Counter(), Counter(), []
    for n in range(3, s.NMAX + 1):
        for nu in s.s14.partitions(n):
            X = [(tuple(l), tuple(m)) for l, m in candidates(nu)]
            if len(X) < 2 or s.kind(nu) == "proved":
                continue
            bottom = tables[n].row(((), nu))
            cols = Counter(s.conj(nu))
            nu_ok = True
            for x in X:
                rB = Counter(s.conj(x[1]))
                dlong = sum(1 for c in s.conj(x[0]) if c >= 2)
                U = s.ONE
                for c, m_c in cols.items():
                    phi = {}
                    for i in range(rB.get(c, 0) + 1):
                        phi = s.add(phi, s.mul(H(c, 0, i), H(c, 1, m_c - i)))
                    U = s.mul(U, phi)
                R = s.to_schur(U)
                row = tables[n].row(x)
                for key, m in bottom.items():
                    true, r = row.get(key, 0), R.get(key, 0)
                    if true != min(m, r):
                        nu_ok = False
                        short[min(m, r) - true] += 1
                        by_dlong[dlong] += 1
                        by_m["m=1" if m == 1 else "m>=2"] += 1
                        if n <= 5:
                            small.append({"nu": nu, "xi": [list(x[0]), list(x[1])], "label": [list(key[0][0]), list(key[0][1])],
                                          "d": key[1], "m": m, "R": r, "true": true})
            if s.kind(nu) == "hook" and nu_ok:
                hooks_ok.append(",".join(map(str, nu)))
    out = {"R1_failures_n_le_5": small, "R2_shortfall": dict(sorted(short.items())),
           "R2_failures_by_long_D_columns": dict(sorted(by_dlong.items())), "R4_by_m": dict(by_m), "R3_hooks_ok": hooks_ok}
    (s.OUT / "typeD17_reads.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
