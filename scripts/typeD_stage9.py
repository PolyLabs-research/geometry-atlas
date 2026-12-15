"""Type D, stage 9 (docs/symmetry/typeD-9-predictions.md): check Q1, lemma L on the top y-degree of each H^xi.

For every xi = (lam'; mu') in stage 8's domain and every k, the piece T_k of H^xi with sign pattern {1..k} and y-degree n(nu) is
decomposed as an S_k x S_{n-k}-module (traces on the closure's basis): T_k = 0 for k > |mu'|, T_{|mu'|} = S^{mu'} x S^{lam'}, and every
constituent (alpha, gamma) has alpha inside mu' and gamma containing lam'.
Writes data/symmetry/typeD9.json.
Run: OMP_NUM_THREADS=1 uv run python scripts/typeD_stage9.py
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder3_data import partitions, z  # noqa: E402
from typeD_stage2 import name, perm_rep  # noqa: E402
from typeD_stage3 import candidates, n_of  # noqa: E402
from typeD_stage5 import closure_spaces  # noqa: E402
from typeD_stage8 import P, character, domain, mono_perm_inv  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def constituents(sp, n, k, e):
    """S_k x S_{n-k}-multiplicities {(alpha, gamma): m} of the piece (k, e)."""
    classes = [(rho, sig) for rho in partitions(k) for sig in partitions(n - k)]
    piv = np.array(sp.piv)
    tr = []
    for rho, sig in classes:
        Pinv = mono_perm_inv(n, e, tuple(perm_rep(rho, sig, k, n)))
        t = int(sp.E[np.arange(len(piv)), Pinv[piv]].sum() % P)
        tr.append(t if t <= P // 2 else t - P)
    out = {}
    for a in partitions(k):
        for g in partitions(n - k):
            m = sum(character(a, rho) * character(g, sig) * t / (z(rho) * z(sig)) for (rho, sig), t in zip(classes, tr))
            mi = round(m)
            assert abs(m - mi) < 1e-6 and mi >= 0
            if mi:
                out[(a, g)] = mi
    return out


def inside(a, b):
    """diagram a inside diagram b."""
    return len(a) <= len(b) and all(x <= y for x, y in zip(a, b))


def main() -> None:
    t0 = time.time()
    res, bad, count = {}, [], 0
    for nu in domain():
        n, top_e = sum(nu), n_of(nu)
        for xi in sorted(candidates(nu)):
            lam, mu = xi
            count += 1
            sp = closure_spaces(xi, n, P)
            pieces = {k: constituents(s, n, k, e) for (k, e), s in sp.items() if e == top_e and s.dim}
            above = [k for k in pieces if k > sum(mu)]
            exact = pieces.get(sum(mu)) == {(tuple(mu), tuple(lam)): 1}
            outside = [(k, a, g) for k, c in pieces.items() for (a, g) in c if not (inside(a, mu) and inside(lam, g))]
            ok = not above and exact and not outside
            res[name(lam, mu)] = res.get(name(lam, mu), {})
            res[name(lam, mu)][".".join(map(str, nu))] = {
                "ks": sorted(pieces), "constituents": sum(sum(c.values()) for c in pieces.values()), "Q1": ok}
            if not ok:
                bad.append([str(nu), name(lam, mu), above, exact, [str(x) for x in outside[:3]]])
        print(f"nu={nu}: done [{time.time() - t0:.0f}s]", flush=True)
    summ = {"orbits": count, "failures": bad, "Q1": count == 338 and not bad, "seconds": round(time.time() - t0)}
    print(json.dumps(summ, indent=1), flush=True)
    (OUT / "typeD9.json").write_text(json.dumps({"summary": summ, "orbits": res}, indent=1, default=str))


if __name__ == "__main__":
    main()
