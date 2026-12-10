"""Stop 16 judge: compare data/nonassociative with data/expected/stop-16.json. A check on no rows fails.

  uv run python -m atlas.stop16.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/nonassociative")
exp = json.loads(Path("data/expected/stop-16.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
CL, LL, OC, IO, JA = (load(x) for x in ("classical_lie_algebras", "lattice_lie_algebras", "octonions", "integral_octonions", "jordan_algebras"))
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


factor = exp["classical"]["in_dual_coxeter_numbers"]
bad = [c["algebra"] for c in CL if not (c["dimension"] == c["stop2_dimension"] and c["diagonal_part"] == c["stop2_rank"] and c["roots"] == c["stop2_roots"]
       and c["cartan_equals_stop2"] and c["brackets_exact_in_basis"] and c["killing_is_that_multiple"] and c["killing_over_trace"] == c["predicted_multiple"]
       == factor[c["algebra"][0]] * c["stop2_dual_coxeter_number"] and c["killing_nondegenerate"] and c["jacobi_checked_on_all_triples"] is not False)]
judge("L1", not bad and len(CL) == exp["classical"]["count"], f"{len(CL)} classical algebras (dimensions {min(c['dimension'] for c in CL)} to {max(c['dimension'] for c in CL)}): dimension, roots and "
      f"Cartan matrix are stop 2's; Killing form = 2n, N - 2, 2n + 2 times the trace form = 2, 1, 2 dual Coxeter numbers (failures {bad}); "
      f"Jacobi on all triples for the {sum(1 for c in CL if c['jacobi_checked_on_all_triples'])} algebras of dimension at most 60", len(CL))
bad = []
for r in LL:
    e = exp["exceptional_lattice"][r["algebra"]]
    if not (r["dimension"] == e["dimension"] == r["stop2_dimension"] and r["bracket_antisymmetric"] and r["jacobi_holds"] and r["killing_factor"] == e["killing_factor"]
            == r["twice_stop2_dual_coxeter_number"] and r["killing_is_factor_times_cartan"] and r["nonzero_for_every_root"] and r["other_pairs_nonzero"] == 0
            and (r["all_unordered_triples"] or (r["algebra"] == "E8" and r["jacobi_triples_checked"] >= 300000))):
        bad.append(r["algebra"])
judge("L2", not bad and len(LL) == 3, f"E6, E7, E8: dimensions {[r['dimension'] for r in LL]}; Jacobi on {[r['jacobi_triples_checked'] for r in LL]} triples "
      f"(all unordered triples: {[r['all_unordered_triples'] for r in LL]}); Killing form on the diagonal part = {[r['killing_factor'] for r in LL]} times stop 2's Cartan matrix; "
      f"values between a root vector and its opposite {[r['killing_root_with_opposite'] for r in LL]} (failures {bad})", len(LL))
o, eo = OC[0], exp["octonions"]
judge("L3", o["norm_multiplicative"] and o["alternative"] and len(json.loads(o["lines"])) == eo["lines"] and o["every_pair_on_one_line"] and o["same_as_stop5_fano_plane"]
      and o["nonassociative_ordered_triples"] == eo["nonassociative_ordered_triples"] and o["those_are_the_triples_off_a_line"] and o["derivations"] == eo["derivations"]
      and o["rank"] == eo["rank"] and o["killing_negative"] == 14 and o["killing_positive"] == 0 and o["stop2_algebras_of_that_dimension_and_rank"] == [eo["type"]] and o["closure_error"] < 1e-9,
      f"norm multiplicative and alternative on {o['samples']} samples; lines {o['lines']} = stop 5's Fano plane: {o['same_as_stop5_fano_plane']}; "
      f"{o['nonassociative_ordered_triples']} non-associative triples, the ones off a line: {o['those_are_the_triples_off_a_line']}; derivations {o['derivations']}, rank {o['rank']}, "
      f"Killing form negative on all {o['killing_negative']}: {o['stop2_algebras_of_that_dimension_and_rank']}", 1)
ei = exp["integral_octonions"]
closed = [r for r in IO if r["closed_under_multiplication"]]
kirmse = next(r for r in IO if r["kirmse"])
judge("L4", len(IO) == ei["lattices"] and len(closed) == ei["closed"] and not kirmse["closed_under_multiplication"] and all(r["elements_of_norm_one"] == 240 and r["root_system_is_e8"] for r in closed),
      f"{len(IO)} lattices, {len(closed)} closed under multiplication (numbers {[r['lattice'] for r in closed]}); Kirmse's closed: {kirmse['closed_under_multiplication']}; "
      f"each closed one has 240 units with the Cartan matrix of E8: {all(r['root_system_is_e8'] for r in closed)}", len(IO))
ej = exp["jordan"]
basics = all(j["commutative"] and j["identity_element"] and j["jordan_identity_on_samples"] and j["samples_where_associativity_fails"] > 0 for j in JA)
dims = [j["dimension"] for j in JA] == ej["dimensions"] and [j["derivations"] for j in JA] == ej["derivations"] and [j["derivations_rank"] for j in JA] == ej["derivation_ranks"] \
    and [j["with_multiplications"] for j in JA] == ej["with_multiplications"] and [j["with_multiplications_rank"] for j in JA] == ej["with_multiplications_ranks"]
jo, jh = JA[3], JA[2]
types = jo["derivations_stop2_candidates"] == ["F4"] and jo["with_multiplications_candidates_with_module"] == ["E6"] and jo["with_multiplications_commuting_matrices"] == 1 \
    and jh["derivations_candidates_with_module"] == ["C3"] and sorted(jh["derivations_stop2_candidates"]) == ["B3", "C3"]
clean = all(j["derivations_closure_error"] < 1e-9 and j["with_multiplications_closure_error"] < 1e-9 and j["with_multiplications_killing"][2] == 0 for j in JA)
judge("L5", basics and dims and types and clean, f"dimensions {[j['dimension'] for j in JA]}; Jordan identity, commutative, identity, not associative: {basics}; derivations "
      f"{[j['derivations'] for j in JA]} of ranks {[j['derivations_rank'] for j in JA]}; with multiplications {[j['with_multiplications'] for j in JA]} of ranks "
      f"{[j['with_multiplications_rank'] for j in JA]}; 52: {jo['derivations_stop2_candidates']}; 78: {jo['with_multiplications_stop2_candidates']} -> with a 27: "
      f"{jo['with_multiplications_candidates_with_module']}; 21: {jh['derivations_stop2_candidates']} -> with a 14: {jh['derivations_candidates_with_module']}", len(JA))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
