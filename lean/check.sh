#!/usr/bin/env bash
# Build the Lean proofs and run every check of docs/symmetry/lean-predictions.md (L1-L4 and the control N1).
#   lean/check.sh              (from anywhere; about 3 minutes once mathlib's cache is in place)
# Needs elan. The toolchain in lean-toolchain bundles leanchecker, leanexport and nanoda_bin. Mathlib's prebuilt
# cache: `lake exe cache get` (otherwise the imported part of mathlib builds from source first).
# leanchecker loads mathlib once per module: expect up to ~20 GB resident (mostly shared memory-mapped files).
set -euo pipefail
cd "$(dirname "$0")"
export LEAN_NUM_THREADS="${LEAN_NUM_THREADS:-2}"
BIN="$(dirname "$(elan which lean)")"
OUT="${OUT:-$(mktemp -d)}"
THMS="cone_coordinates two_le_card_supp extreme_point_support control_sign_needed example_A3 sub_act_eq
  key_inequality row_eq_zero_iff equal_edge_entries_iff T_eq T_products flip_symmetry factor_two"
NAMES=""
for t in $THMS; do NAMES="$NAMES AtlasProofs.$t"; done

nanoda_config() {  # export file, names to print -> config with only the three standard axioms permitted
  local pp=""
  for t in $2; do pp="$pp${pp:+, }\"$t\""; done
  cat <<JSON
{"export_file_path": "$1", "use_stdin": false,
 "permitted_axioms": ["propext", "Classical.choice", "Quot.sound"], "unpermitted_axiom_hard_error": true,
 "nat_extension": true, "string_extension": true, "print_success_message": true,
 "pp_declars": [$pp], "pp_to_stdout": true,
 "pp_options": {"all": false, "explicit": false, "universes": false, "notation": true, "proofs": false,
                "indent": 2, "width": 110, "declar_sep": "\n\n"}}
JSON
}

echo "== L1: build (no sorry may remain)"
lake build
if grep -n 'sorry' AtlasProofs/*.lean; then echo "L1 FAILED: sorry in the library"; exit 1; fi
echo "== L3: axioms of the 13 theorems (only propext, Classical.choice, Quot.sound allowed)"
lake env lean Axioms.lean > "$OUT/axioms.txt" 2>&1
grep 'depends on axioms' "$OUT/axioms.txt"
n=$(grep -c 'depends on axioms' "$OUT/axioms.txt" || true)
bad=$(grep 'depends on axioms' "$OUT/axioms.txt" | sed -E 's/.*\[(.*)\]/\1/' | tr ',' '\n' | tr -d ' ' \
  | grep -v -x -E 'propext|Classical.choice|Quot.sound' | wc -l || true)
if [ "$n" -ne 13 ] || [ "$bad" -ne 0 ]; then echo "L3 FAILED: $n theorems listed, $bad other axioms"; exit 1; fi
echo "L3 held"
echo "== L2: statements and definitions unchanged since the registration commit"
python3 -I ../scripts/lean_statements_check.py 311141d
echo "== L4a: leanchecker replays the project's modules through the Lean kernel"
lake env leanchecker --verbose AtlasProofs
echo "== L4b: export of the 13 theorems and their dependencies, checked by nanoda (which prints the 13 statements)"
lake env leanexport AtlasProofs -- $NAMES > "$OUT/export.ndjson"
echo "export: $(stat -c %s "$OUT/export.ndjson") bytes"
nanoda_config "$OUT/export.ndjson" "$NAMES" > "$OUT/nanoda.json"
"$BIN/nanoda_bin" "$OUT/nanoda.json"
echo "== L4c: the same export, checked by the Lean kernel from scratch"
lake env leanchecker --from-export "$OUT/export.ndjson"
echo "== N1: control, a false statement proved by sorry"
mkdir -p "$OUT/n1"
lake env lean --root=controls -o "$OUT/n1/N1.olean" controls/N1.lean > "$OUT/n1/axioms.txt" 2>&1
grep 'depends on axioms' "$OUT/n1/axioms.txt"
if ! grep -q 'sorryAx' "$OUT/n1/axioms.txt"; then echo "N1 FAILED: #print axioms did not show sorryAx"; exit 1; fi
lake env bash -c "LEAN_PATH=\"\$LEAN_PATH:$OUT/n1\" leanexport N1 -- N1.bad" > "$OUT/n1/export.ndjson"
nanoda_config "$OUT/n1/export.ndjson" "" > "$OUT/n1/nanoda.json"
if "$BIN/nanoda_bin" "$OUT/n1/nanoda.json"; then
  echo "N1 FAILED: nanoda accepted a proof by sorry"; exit 1
fi
echo "N1 held: nanoda rejected the proof by sorry"
echo "== all checks done (outputs in $OUT)"
