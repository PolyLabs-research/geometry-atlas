"""Type D, stage 21 (docs/symmetry/typeD-21-predictions.md, registered at d15dd75): exchanging the tableaux.

For every bitableau T = (T'; T'') of content nu, every nu with NMIN <= n <= NMAX (default 8..11), and T* = (T''; T'):
  W1: L(T*) = nu - L(T)        W2: deg(T*) = deg(T) + 2|L(T)| - n
with stage 19's level L (block counts N_j after Lascoux-Schuetzenberger reflections, joined) and degree |beta| + 2(n(nu) - charge).
Reads: do the block counts complement (N_j(T*) = nu_j - N_j(T) for every head j)? The spread of charge(T'T'') - charge(T''T')
against |alpha|.
Writes data/symmetry/typeD21.json (one section per n, so a long run keeps what it has done).
Run: .venv/bin/python scripts/typeD_stage21.py [NMIN NMAX]
"""

from __future__ import annotations

import json
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder3_data import charge  # noqa: E402
from typeD_stage14 import partitions  # noqa: E402
from typeD_stage19 import N_of  # noqa: E402
from typeD_stage19_look import bitableaux, heads, n_of, xi_jd  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "data/symmetry"


def counts_degree_level(nu, be, w1, w2):
    w = w1 + w2
    ch = charge(w)
    deg = sum(be) + 2 * (n_of(nu) - ch)
    N, lev = {}, [0] * len(nu)
    for j in heads(nu):
        N[j] = sum(1 for a in w1 if a == 1) if j == 0 else N_of(list(w), len(w1), j)
        lev = [max(p, q) for p, q in zip(lev, xi_jd(nu, j, nu[j] - N[j]))]
    return ch, deg, N, tuple(lev)


def main() -> None:
    nmin, nmax = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (8, 11)
    path = OUT / "typeD21.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for n in range(nmin, nmax + 1):
        t0 = time.time()
        tal = Counter()
        fails = []
        diff_vs_alpha = Counter()
        for nu in partitions(n):
            for al, be, w1, w2, a in bitableaux(nu):
                ch, d, N, lev = counts_degree_level(nu, be, w1, w2)
                ch2, d2, N2, lev2 = counts_degree_level(nu, al, w2, w1)
                comp = tuple(p - q for p, q in zip(nu, lev))
                w1ok, w2ok = lev2 == comp, d2 - d == 2 * sum(lev) - n
                tal["copies"] += 1
                tal["W1"] += w1ok
                tal["W2"] += w2ok
                tal["N_complement"] += all(N2[j] == nu[j] - N[j] for j in N)
                diff_vs_alpha[(ch - ch2) - (-sum(al))] += 1      # = |L| when W2 holds
                if not (w1ok and w2ok) and len(fails) < 20:
                    fails.append({"nu": nu, "alpha": al, "beta": be, "w1": w1, "w2": w2, "deg": d, "level": lev,
                                  "deg_star": d2, "level_star": lev2})
        out[str(n)] = {**dict(tal), "fails": fails,
                       "charge_change_plus_alpha": {str(k): v for k, v in sorted(diff_vs_alpha.items())},
                       "seconds": round(time.time() - t0, 1)}
        path.write_text(json.dumps(out, indent=1))
        print(f"n={n}: W1 {tal['W1']}/{tal['copies']}, W2 {tal['W2']}/{tal['copies']}, "
              f"N_j complement {tal['N_complement']}/{tal['copies']} [{time.time() - t0:.1f} s]", flush=True)


if __name__ == "__main__":
    main()
