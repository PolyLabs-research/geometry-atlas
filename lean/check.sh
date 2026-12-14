#!/usr/bin/env bash
# Build the Lean proofs and run every check of docs/symmetry/lean-predictions.md (L1-L4, and amendment 1's
# axiom scan and tamper controls T1, T2), of docs/symmetry/lean-star-predictions.md (LS1-LS4) and of
# docs/symmetry/exponent-law-predictions.md (X4).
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
  key_inequality row_eq_zero_iff equal_edge_entries_iff T_eq T_products flip_symmetry factor_two
  star_leaf star_center star_eigenspace star_minus_one star_plane star_shift star_closed_form snub_factor_two fold_cosine
  powers_nonsingular odd_powers_nonsingular pfaffian_powers_nonsingular parity_orthogonal"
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
if grep -rn 'sorry' --include='*.lean' . --exclude-dir=.lake; then echo "L1 FAILED: sorry in a Lean file"; exit 1; fi
echo "== L3/LS3: axioms of the 26 theorems (only propext, Classical.choice, Quot.sound allowed)"
lake env lean Axioms.lean > "$OUT/axioms.txt" 2>&1
grep 'depends on axioms' "$OUT/axioms.txt"
n=$(grep -c 'depends on axioms' "$OUT/axioms.txt" || true)
bad=$(grep 'depends on axioms' "$OUT/axioms.txt" | sed -E 's/.*\[(.*)\]/\1/' | tr ',' '\n' | tr -d ' ' \
  | grep -v -x -E 'propext|Classical.choice|Quot.sound' | wc -l || true)
if [ "$n" -ne 26 ] || [ "$bad" -ne 0 ]; then echo "L3 FAILED: $n theorems listed, $bad other axioms"; exit 1; fi
echo "L3 held"
echo "== L2/LS2: statements and definitions unchanged since their registration commits"
python3 -I ../scripts/lean_statements_check.py
echo "== L4a: leanchecker replays the project's modules through the Lean kernel"
lake env leanchecker --verbose AtlasProofs
echo "== L4b: export of the 26 theorems and their dependencies, checked by nanoda (which prints the 26 statements)"
lake env leanexport AtlasProofs -- $NAMES > "$OUT/export.ndjson"
echo "export: $(stat -c %s "$OUT/export.ndjson") bytes"
nanoda_config "$OUT/export.ndjson" "$NAMES" > "$OUT/nanoda.json"
"$BIN/nanoda_bin" "$OUT/nanoda.json"
echo "== L4c: the same export, checked by the Lean kernel from scratch"
lake env leanchecker --from-export "$OUT/export.ndjson"
echo "== L4d: axiom scan of the export (exactly propext, Classical.choice, Quot.sound)"
python3 -I ../scripts/lean_export_tamper.py axioms "$OUT/export.ndjson"
echo "== Controls T1 and T2: tampered copies of the export (no Lean file is changed)"
python3 -I ../scripts/lean_export_tamper.py tamper "$OUT/export.ndjson" "$OUT/tamper"
nanoda_config "$OUT/tamper/t1.ndjson" "" > "$OUT/tamper/t1.json"
nanoda_config "$OUT/tamper/t2.ndjson" "" > "$OUT/tamper/t2.json"
expect_reject() {  # label, command...: the control holds only if the command fails
  local label="$1"; shift
  if "$@"; then echo "$label: ACCEPTED -- control FAILED"; exit 1; else echo "$label: rejected, as predicted"; fi
}
expect_accept() {
  local label="$1"; shift
  if "$@"; then echo "$label: accepted, as predicted"; else echo "$label: REJECTED -- not as predicted"; exit 1; fi
}
expect_reject "T1 nanoda" "$BIN/nanoda_bin" "$OUT/tamper/t1.json"
expect_reject "T1 leanchecker --from-export" lake env leanchecker --from-export "$OUT/tamper/t1.ndjson"
expect_reject "T2 nanoda" "$BIN/nanoda_bin" "$OUT/tamper/t2.json"
expect_accept "T2 leanchecker --from-export (no axiom list)" lake env leanchecker --from-export "$OUT/tamper/t2.ndjson"
expect_reject "T2 axiom scan" python3 -I ../scripts/lean_export_tamper.py axioms "$OUT/tamper/t2.ndjson"
echo "== all checks done (outputs in $OUT)"
