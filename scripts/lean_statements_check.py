"""Prediction L2 of docs/symmetry/lean-predictions.md: the 13 registered Lean statements, and the definitions they use,
are unchanged since the registration commit; only their `sorry` proofs were replaced.

Compares, for each name, the text from `theorem NAME` (or `def NAME`) up to `:= by` (theorems) or up to the first blank
line (definitions), between the registration commit and the working tree.

    python3 scripts/lean_statements_check.py [REGISTRATION_COMMIT]
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REG = sys.argv[1] if len(sys.argv) > 1 else "311141d"
FILES = ["Basic", "ConeVertices", "KeyInequality", "Uniqueness", "ProductForm"]
THEOREMS = ["cone_coordinates", "two_le_card_supp", "extreme_point_support", "control_sign_needed", "example_A3",
            "sub_act_eq", "key_inequality", "row_eq_zero_iff", "equal_edge_entries_iff", "T_eq", "T_products",
            "flip_symmetry", "factor_two"]
DEFS = ["refl", "act", "supp", "coneSection", "T", "coxA4", "coxB4", "coxF4", "nu"]


def texts(src: str) -> dict[str, str]:
    out = {}
    for name in THEOREMS:
        m = re.search(rf"^theorem {re.escape(name)}\b.*?:= by\n", src, re.S | re.M)
        if m:
            out[name] = m.group(0)
    for name in DEFS:
        m = re.search(rf"^(noncomputable )?def {re.escape(name)}\b.*?(?=\n\n|\Z)", src, re.S | re.M)
        if m:
            out[name] = m.group(0)
    return out


def main() -> int:
    old, new = {}, {}
    for f in FILES:
        path = f"lean/AtlasProofs/{f}.lean"
        old_src = subprocess.run(["git", "-C", str(ROOT), "show", f"{REG}:{path}"], check=True, capture_output=True,
                                 text=True).stdout
        new_src = (ROOT / path).read_text()
        old.update(texts(old_src))
        new.update(texts(new_src))
    bad = 0
    for name in THEOREMS + DEFS:
        if name not in old or name not in new:
            print(f"MISSING  {name}: registered={name in old} now={name in new}")
            bad += 1
        elif old[name] != new[name]:
            print(f"CHANGED  {name}")
            bad += 1
        else:
            print(f"same     {name}")
    print(f"L2 {'HELD' if bad == 0 else 'FAILED'}: {len(THEOREMS)} statements and {len(DEFS)} definitions compared "
          f"with {REG}, {bad} differ")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
