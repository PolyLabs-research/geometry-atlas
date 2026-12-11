"""Stop 22 build: quantum theory. Spin and su(3), hidden symmetries of the Coulomb potential and the oscillator,
Bell inequalities and contextuality, the geometry of Pauli operators, stabiliser codes, qubit states as designs.
Writes data/quantum/."""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.linalg import expm
from scipy.optimize import minimize

from atlas.diffgeo import hopf
from atlas.quantum import (I2, PAULI, X, Y, Z, bloch, code_projector, commuting_with, count_symplectic_bases, frame_potentials, from_string,
                           grouped_eigenvalues, isotropic_subspaces, kron, omega, pauli_operator, radial_levels, real_algebra, span,
                           spin_matrices, stabiliser_states, state_of, su3_representations, total, weight, weight_table)
from atlas.topology import binary_icosahedral

OUT = Path("data/quantum")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def distance_print(P):
    P = np.asarray(P, dtype=float)
    P = P - P.mean(axis=0)
    r = np.linalg.norm(P, axis=1).mean()
    return np.sort(np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)[np.triu_indices(len(P), 1)]) / r


def frac(x, top=12):
    return str(Fraction(x).limit_denominator(top))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    rng = np.random.default_rng(22)
    load = lambda p: pq.read_table(p).to_pylist()
    shapes = {s["name"]: s for s in load("data/coxeter/shapes.parquet") if s["name"]}
    irreps = load("data/harmonic/lie_irreps.parquet")
    comm = lambda a, b: a @ b - b @ a

    # ---- 1. spin, su(3), Clifford algebras
    a1 = {tuple(r["weight"]): Fraction(r["casimir_num"], r["casimir_den"]) for r in irreps if r["algebra"] == "A1"}
    srow = []
    for two_j in range(1, 9):
        Jx, Jy, Jz = spin_matrices(two_j)
        j = two_j / 2
        err = max(np.abs(comm(Jx, Jy) - 1j * Jz).max(), np.abs(comm(Jy, Jz) - 1j * Jx).max(), np.abs(comm(Jz, Jx) - 1j * Jy).max())
        C = Jx @ Jx + Jy @ Jy + Jz @ Jz
        s3 = a1.get((two_j,))
        srow.append({"spin": frac(j, 2), "dimension": two_j + 1, "commutator_error": float(err), "j_times_j_plus_1": j * (j + 1),
                     "casimir_error": float(np.abs(C - j * (j + 1) * np.eye(two_j + 1)).max()),
                     "stop3_casimir": str(s3) if s3 is not None else None, "twice_equals_stop3": (abs(2 * j * (j + 1) - float(s3)) < 1e-12) if s3 is not None else None})
    write(srow, OUT / "spins.parquet")
    crow = []
    for two_a, two_b in itertools.combinations_with_replacement(range(1, 7), 2):
        Jt = total([spin_matrices(two_a), spin_matrices(two_b)])
        found = [[(-1 + math.sqrt(1 + 4 * max(v, 0))) / 2, m] for v, m in grouped_eigenvalues(sum(J @ J for J in Jt))]
        want = [[abs(two_a - two_b) / 2 + k, int(abs(two_a - two_b) + 2 * k + 1)] for k in range(min(two_a, two_b) + 1)]
        crow.append({"j1": frac(two_a / 2, 2), "j2": frac(two_b / 2, 2), "dimension": (two_a + 1) * (two_b + 1),
                     "total_spins_found": json.dumps([[frac(J, 2), m] for J, m in found]),
                     "as_predicted": len(found) == len(want) and all(abs(f[0] - w[0]) < 1e-8 and f[1] == w[1] for f, w in zip(found, want))})
    write(crow, OUT / "clebsch_gordan.parquet")
    turn = 0.0
    for _ in range(20):
        nvec = rng.normal(size=3)
        nvec /= np.linalg.norm(nvec)
        turn = max(turn, float(np.abs(expm(-1j * math.pi * sum(c * P for c, P in zip(nvec, PAULI))) + I2).max()))
    Q = binary_icosahedral()
    rots = {}
    for a, b, c, d in Q:
        U = np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])
        R = np.array([[0.5 * np.trace(PAULI[i] @ U @ PAULI[j] @ U.conj().T).real for j in range(3)] for i in range(3)])
        rots.setdefault(tuple(np.round(R, 6).ravel()), []).append(R)
    Rs = [v[0] for v in rots.values()]
    five = next(R for R in Rs if abs(np.trace(R) - (1 + 2 * math.cos(2 * math.pi / 5))) < 1e-9)
    w, v = np.linalg.eig(five)
    axis = v[:, int(np.argmin(np.abs(w - 1)))].real
    orbit = {tuple(np.round(R @ axis, 6)): R @ axis for R in Rs}
    ico = coordinates(shapes["icosahedron"]["shape"], 3)
    closed = all(tuple(np.round(A @ B, 6).ravel()) in rots for A in Rs[:12] for B in Rs)
    log["spin_rotations"] = {"full_turn_plus_identity": turn, "quaternions": len(Q), "rotations": len(Rs), "each_hit": sorted({len(v) for v in rots.values()}),
                             "all_proper": bool(all(abs(np.linalg.det(R) - 1) < 1e-9 for R in Rs)), "closed_under_products": bool(closed),
                             "orbit_of_a_fivefold_axis": len(orbit),
                             "orbit_has_stop1_icosahedron_distances": bool(len(orbit) == 12 and np.abs(distance_print(list(orbit.values())) - distance_print(ico)).max() < 1e-6),
                             "stop1_order_of_H3": next(g["order"] for g in load("data/coxeter/groups.parquet") if g["group"] == "H3")}
    reps = su3_representations()
    a2 = {}
    for r in irreps:
        if r["algebra"] == "A2":
            a2.setdefault(Fraction(r["casimir_num"], r["casimir_den"]), set()).add(int(r["dimension"]))
    prow = []
    for name, factors in (("3 x 3bar", ["3", "3bar"]), ("3 x 3", ["3", "3"]), ("3 x 3 x 3", ["3", "3", "3"]), ("3 x 3 x 3bar", ["3", "3", "3bar"]), ("8 x 8", ["8", "8"])):
        Tt = total([reps[f] for f in factors])
        vals = [[Fraction(v).limit_denominator(3), m] for v, m in grouped_eigenvalues(2 * sum(T @ T for T in Tt))]
        prow.append({"product": name, "dimension": Tt[0].shape[0], "casimir_multiplicities": json.dumps([[str(v), m] for v, m in vals]),
                     "stop3_dimensions_at_these_values": json.dumps([sorted(a2.get(v, [])) for v, _ in vals]),
                     "multiplicity_is_a_sum_of_stop3_dimensions": [bool(a2.get(v)) and m % min(a2[v]) == 0 for v, m in vals]})
    write(prow, OUT / "su3_products.parquet")
    alpha = [np.block([[np.zeros((2, 2)), P], [P, np.zeros((2, 2))]]) for P in PAULI]
    beta = np.diag([1, 1, -1, -1]).astype(complex)
    cl15 = {(c["generators"], c["square"]): c for c in load("data/noncommutative/clifford_algebras.parquet")}
    arow = []
    for name, gens in (("Pauli matrices", PAULI), ("Dirac matrices", alpha + [beta])):
        sp_dim, com_dim = real_algebra(gens)
        anti = max(float(np.abs(g @ h + h @ g - 2 * (i == k) * np.eye(len(g))).max()) for i, g in enumerate(gens) for k, h in enumerate(gens))
        c15 = cl15[(len(gens), 1)]
        arow.append({"algebra": name, "generators": len(gens), "anticommutation_error": anti, "real_span": sp_dim, "real_commutant": com_dim, "real_module_dimension": 2 * len(gens[0]),
                     "stop15_span": c15["span_dimension"], "stop15_commutant": c15["commuting_algebra_dimension"], "stop15_module_dimension": c15["module_dimension"]})
    write(arow, OUT / "clifford.parquet")
    dirac = 0.0
    for _ in range(20):
        p, m = rng.normal(size=3), abs(rng.normal()) + 0.1
        ev = np.linalg.eigvalsh(sum(c * a for c, a in zip(p, alpha)) + m * beta)
        e = math.sqrt(p @ p + m * m)
        dirac = max(dirac, float(np.abs(ev - np.array([-e, -e, e, e])).max()))
    log["dirac_spectrum_error"] = dirac
    print(f"  spin: {sum(c['as_predicted'] for c in crow)} of {len(crow)} products; rotations {log['spin_rotations']}; su(3) {[(p['product'], p['casimir_multiplicities']) for p in prow]}; "
          f"Clifford {[(a['algebra'], a['real_span'], a['real_commutant']) for a in arow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. radial equations and hidden symmetries
    lrow = []
    for l in range(5):
        for k, (e, v, im) in enumerate(radial_levels(lambda r: -1 / r, l, 200.0, 600, 5 - l)):
            n = l + 1 + k
            lrow.append({"potential": "-1/r", "l": l, "radial_number": k, "shell": n, "energy": e, "expected": -1 / (2 * n * n), "mean_potential": v, "imaginary_part": im})
    for l in range(6):
        for k, (e, v, im) in enumerate(radial_levels(lambda r: r * r / 2, l, 14.0, 200, (5 - l) // 2 + 1)):
            N = 2 * k + l
            lrow.append({"potential": "r^2/2", "l": l, "radial_number": k, "shell": N, "energy": e, "expected": N + 1.5, "mean_potential": v, "imaginary_part": im})
    for l in range(3):
        for k, (e, v, im) in enumerate(radial_levels(lambda r: -np.exp(-r / 20) / r, l, 400.0, 800, 3 - l)):
            lrow.append({"potential": "-exp(-r/20)/r", "l": l, "radial_number": k, "shell": l + 1 + k, "energy": e, "expected": None, "mean_potential": v, "imaginary_part": im})
    write(lrow, OUT / "radial_levels.parquet")
    sphere = next(s for s in load("data/globalanalysis/space_form_spectra.parquet") if s["class"] == 1)["multiplicities_k_0_to_120"]
    a2dim = {tuple(r["weight"]): int(r["dimension"]) for r in irreps if r["algebra"] == "A2"}
    hrow = []
    for n in range(1, 6):
        ls = [r["l"] for r in lrow if r["potential"] == "-1/r" and r["shell"] == n]
        spread = max(abs(r["energy"] - r["expected"]) for r in lrow if r["potential"] == "-1/r" and r["shell"] == n)
        hrow.append({"system": "Coulomb", "shell": n, "angular_momenta": sorted(ls), "dimension": sum(2 * l + 1 for l in ls), "largest_error": spread,
                     "joined_table": "stop 20, 3-sphere, degree n - 1", "joined_dimension": sphere[n - 1], "joined_eigenvalue": (n - 1) * (n + 1)})
    for N in range(6):
        ls = [r["l"] for r in lrow if r["potential"] == "r^2/2" and r["shell"] == N]
        spread = max(abs(r["energy"] - r["expected"]) for r in lrow if r["potential"] == "r^2/2" and r["shell"] == N)
        hrow.append({"system": "oscillator", "shell": N, "angular_momenta": sorted(ls), "dimension": sum(2 * l + 1 for l in ls), "largest_error": spread,
                     "joined_table": "stop 3, su(3), weight (N, 0)", "joined_dimension": a2dim.get((N, 0)), "joined_eigenvalue": None})
    write(hrow, OUT / "shells.parquet")
    orow = []
    for n in range(1, 7):
        J = spin_matrices(n - 1) if n > 1 else [np.zeros((1, 1), dtype=complex)] * 3
        d = n
        J1 = [np.kron(a, np.eye(d)) for a in J]
        J2 = [np.kron(np.eye(d), a) for a in J]
        Lv, Mv = [a + b for a, b in zip(J1, J2)], [a - b for a, b in zip(J1, J2)]
        L2 = sum(a @ a for a in Lv)
        found = [[(-1 + math.sqrt(1 + 4 * max(v, 0))) / 2, m] for v, m in grouped_eigenvalues(L2)]
        orow.append({"n": n, "dimension": d * d, "angular_momenta_found": json.dumps([[int(round(l)), m] for l, m in found]),
                     "each_l_below_n_once": [[int(round(l)), m] for l, m in found] == [[l, 2 * l + 1] for l in range(n)],
                     "L_dot_M": float(np.abs(sum(a @ b for a, b in zip(Lv, Mv))).max()),
                     "L2_plus_M2_minus_n2_plus_1": float(np.abs(L2 + sum(a @ a for a in Mv) - (n * n - 1) * np.eye(d * d)).max()),
                     "stop20_eigenvalue_at_degree_n_minus_1": (n - 1) * (n + 1), "stop20_multiplicity": sphere[n - 1]})
    write(orow, OUT / "so4_shells.parquet")
    print(f"  radial levels: largest error Coulomb {max(abs(r['energy'] - r['expected']) for r in lrow if r['potential'] == '-1/r'):.1e}, oscillator "
          f"{max(abs(r['energy'] - r['expected']) for r in lrow if r['potential'] == 'r^2/2'):.1e}; screened {[(r['shell'], r['l'], round(r['energy'], 6)) for r in lrow if r['expected'] is None]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Bell inequalities and the magic square
    brow = []
    classical = max(a1_ * b1 + a1_ * b2 + a2_ * b1 - a2_ * b2 for a1_, a2_, b1, b2 in itertools.product((1, -1), repeat=4))
    singlet = np.array([0, 1, -1, 0]) / math.sqrt(2)
    sig = lambda v: sum(c * P for c, P in zip(v, PAULI))

    def chsh_operator(vs):
        a1_, a2_, b1, b2 = (v / np.linalg.norm(v) for v in vs)
        return kron(sig(a1_), sig(b1)) + kron(sig(a1_), sig(b2)) + kron(sig(a2_), sig(b1)) - kron(sig(a2_), sig(b2))

    best = 0.0
    for _ in range(20):
        res = minimize(lambda z: -abs(float((singlet.conj() @ chsh_operator(z.reshape(4, 3)) @ singlet).real)), rng.normal(size=12), method="BFGS", options={"gtol": 1e-10})
        best = max(best, -res.fun)
    top_eig = max(float(np.linalg.eigvalsh(chsh_operator(rng.normal(size=(4, 3)))).max()) for _ in range(1000))
    corr = 0.0
    for _ in range(20):
        u, v = rng.normal(size=3), rng.normal(size=3)
        u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
        corr = max(corr, abs(float((singlet.conj() @ kron(sig(u), sig(v)) @ singlet).real) + u @ v))
    brow.append({"test": "CHSH", "assignments": 16, "largest_classical_value": float(classical), "quantum_value": best, "largest_eigenvalue_seen": top_eig,
                 "tsirelson_bound": 2 * math.sqrt(2), "assignments_matching_quantum_values": None, "note": f"singlet correlation differs from minus the cosine by at most {corr:.1e}"})
    log["singlet_correlation_error"] = corr
    terms = [("XXX", 1), ("XYY", -1), ("YXY", -1), ("YYX", -1)]
    op = {"X": X, "Y": Y}
    Mer = sum(s * kron(*[op[c] for c in t]) for t, s in terms)
    ghz = np.zeros(8)
    ghz[0] = ghz[7] = 1 / math.sqrt(2)
    cl, match = -10, 0
    for vals in itertools.product((1, -1), repeat=6):
        val = {("X", q): vals[q] for q in range(3)} | {("Y", q): vals[3 + q] for q in range(3)}
        prods = [np.prod([val[(c, q)] for q, c in enumerate(t)]) for t, _ in terms]
        cl = max(cl, sum(s * p for (_, s), p in zip(terms, prods)))
        match += prods == [1, -1, -1, -1]
    brow.append({"test": "Mermin, 3 qubits", "assignments": 64, "largest_classical_value": float(cl), "quantum_value": float((ghz @ Mer @ ghz).real),
                 "largest_eigenvalue_seen": float(np.linalg.eigvalsh(Mer).max()), "tsirelson_bound": 4.0, "assignments_matching_quantum_values": int(match),
                 "note": "quantum values of XXX, XYY, YXY, YYX on the state: " + str([round(float((ghz @ kron(*[op[c] for c in t]) @ ghz).real), 12) for t, _ in terms])})
    square = [["XI", "IX", "XX"], ["IY", "YI", "YY"], ["XY", "YX", "ZZ"]]
    P1 = {"I": I2, "X": X, "Y": Y, "Z": Z}
    sq_ops = [[kron(P1[s[0]], P1[s[1]]) for s in row] for row in square]
    signs = []
    for line in [sq_ops[r] for r in range(3)] + [[sq_ops[r][c] for r in range(3)] for c in range(3)]:
        prod = line[0] @ line[1] @ line[2]
        assert np.abs(prod - prod[0, 0] * np.eye(4)).max() < 1e-12
        signs.append(int(round(prod[0, 0].real)))
    most, all_ok = 0, 0
    for vals in itertools.product((1, -1), repeat=9):
        g = np.array(vals).reshape(3, 3)
        ok = sum(int(g[r].prod() == signs[r]) for r in range(3)) + sum(int(g[:, c].prod() == signs[3 + c]) for c in range(3))
        most, all_ok = max(most, ok), all_ok + (ok == 6)
    brow.append({"test": "Peres-Mermin square", "assignments": 512, "largest_classical_value": float(most), "quantum_value": 6.0, "largest_eigenvalue_seen": None,
                 "tsirelson_bound": None, "assignments_matching_quantum_values": int(all_ok), "note": f"products of the three rows and three columns: {signs}"})
    write(brow, OUT / "bell.parquet")
    print(f"  Bell: {[(b['test'], b['largest_classical_value'], round(b['quantum_value'], 9), b['assignments_matching_quantum_values']) for b in brow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. the geometry of Pauli operators
    grow = []
    stop5 = {}
    for r in load("data/combinatorics/incidences.parquet"):
        if r["geometry"] == "PG(3,2)":
            stop5.setdefault(r["block"], set()).add(r["point"])
    stop5_lines = {frozenset(v) for v in stop5.values()}
    n = 2
    pts = list(range(1, 16))
    triples = {frozenset((a, b, a ^ b)) for a, b in itertools.combinations(pts, 2)}
    lines2 = sorted((t for t in triples if all(omega(a, b, n) == 0 for a, b in itertools.combinations(t, 2))), key=sorted)
    in_stop5 = {frozenset(v - 1 for v in t) for t in triples} == stop5_lines
    line_sign = {}
    for t in lines2:
        a, b, c = sorted(t)
        prod = pauli_operator(a, n) @ pauli_operator(b, n) @ pauli_operator(c, n)
        line_sign[t] = int(round(prod[0, 0].real))
    squares = set()
    for rows3 in itertools.combinations(lines2, 3):
        cover = frozenset().union(*rows3)
        if len(cover) != 9:
            continue
        cols = [l for l in lines2 if l not in rows3 and l <= cover and all(len(l & r) == 1 for r in rows3)]
        if len(cols) == 3:
            squares.add(frozenset(rows3) | frozenset(cols))
    spreads = []

    def split(rest, chosen):
        if not rest:
            spreads.append(list(chosen))
            return
        first = min(rest)
        for l in lines2:
            if first in l and l <= rest:
                split(rest - l, chosen + [l])

    split(frozenset(pts), [])

    def basis_of(line):
        a, b = sorted(line)[:2]
        A, B = pauli_operator(a, n), pauli_operator(b, n)
        out = []
        for s1, s2 in itertools.product((1, -1), repeat=2):
            P = (np.eye(4) + s1 * A) @ (np.eye(4) + s2 * B) / 4
            col = int(np.argmax(np.abs(np.diag(P))))
            out.append(P[:, col] / np.linalg.norm(P[:, col]))
        return np.array(out)

    unbiased = 0.0
    for sp_ in spreads:
        bases = [basis_of(l) for l in sp_]
        for B1, B2 in itertools.combinations(bases, 2):
            unbiased = max(unbiased, float(np.abs(np.abs(B1.conj() @ B2.T) ** 2 - 0.25).max()))
    brute = 0
    basis4 = [1, 2, 4, 8]
    want = [[omega(a, b, n) for b in basis4] for a in basis4]
    for images in itertools.product(range(16), repeat=4):
        if [[omega(a, b, n) for b in images] for a in images] == want:
            brute += 1
    orders = {g["group"]: g["order"] for g in load("data/coxeter/groups.parquet")}
    grow.append({"qubits": 2, "operators": len(pts), "triples_a_b_ab": len(triples), "triples_are_stop5_lines_of_PG_3_2": bool(in_stop5),
                 "commuting_triples": len(lines2), "commuting_triples_through_each": sorted({sum(1 for l in lines2 if p in l) for p in pts}),
                 "largest_commuting_sets": len(lines2), "sets_through_each": sorted({sum(1 for l in lines2 if p in l) for p in pts}),
                 "magic_squares": len(squares), "squares_with_an_odd_number_of_minus_signs": sum(1 for s in squares if sum(line_sign[l] == -1 for l in s) % 2 == 1),
                 "splits_into_commuting_triples": len(spreads), "unbiasedness_error": unbiased,
                 "maps_preserving_commutation": count_symplectic_bases(list(range(16)), 2), "the_same_by_trying_all_matrices": brute,
                 "stop1_group": "A5", "stop1_order": orders["A5"]})
    n = 3
    pts3 = list(range(1, 64))
    lines3 = {frozenset((a, b, a ^ b)) for a, b in itertools.combinations(pts3, 2) if omega(a, b, n) == 0}
    planes3 = isotropic_subspaces(3, 3)
    t1 = time.time()
    sp6 = count_symplectic_bases(list(range(64)), 3)
    grow.append({"qubits": 3, "operators": len(pts3), "triples_a_b_ab": len({frozenset((a, b, a ^ b)) for a, b in itertools.combinations(pts3, 2)}),
                 "triples_are_stop5_lines_of_PG_3_2": None, "commuting_triples": len(lines3),
                 "commuting_triples_through_each": sorted({sum(1 for l in lines3 if p in l) for p in pts3}),
                 "largest_commuting_sets": len(planes3), "sets_through_each": sorted({sum(1 for s in planes3 if p in s) for p in pts3}),
                 "magic_squares": None, "squares_with_an_odd_number_of_minus_signs": None, "splits_into_commuting_triples": None, "unbiasedness_error": None,
                 "maps_preserving_commutation": sp6, "the_same_by_trying_all_matrices": None, "stop1_group": "E7", "stop1_order": orders["E7"]})
    write(grow, OUT / "pauli_geometry.parquet")
    write([{"operators": sorted(t), "commuting": t in set(lines2), "product_sign": line_sign.get(t)} for t in sorted(triples, key=sorted)], OUT / "pauli_lines_2_qubits.parquet")
    lag = {1: {frozenset({1}), frozenset({2}), frozenset({3})}, 2: set(lines2), 3: planes3}
    states = {k: stabiliser_states(k, lag[k]) for k in (1, 2, 3)}
    print(f"  Pauli geometry: {[{k: g[k] for k in ('qubits', 'commuting_triples', 'largest_commuting_sets', 'magic_squares', 'splits_into_commuting_triples', 'maps_preserving_commutation')} for g in grow]}; "
          f"Sp(6,2) counted in {time.time() - t1:.0f}s; stabiliser states {[len(states[k]) for k in (1, 2, 3)]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. stabiliser codes
    fano = {}
    for r in load("data/combinatorics/incidences.parquet"):
        if r["geometry"] == "PG(2,2)":
            fano.setdefault(r["block"], set()).add(r["point"])
    fano_lines = [frozenset(v) for v in fano.values()]
    bits = lambda pts_: int("".join("1" if q in pts_ else "0" for q in range(7)), 2)
    comps = [bits(set(range(7)) - l) for l in fano_lines]
    chosen = []
    for c in comps:                                                   # three independent complements
        if c not in span(chosen):
            chosen.append(c)
    codes = [("5 qubits", 5, [from_string(s) for s in ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ")]),
             ("7 qubits (Fano plane)", 7, [c << 7 for c in chosen] + chosen),
             ("4 qubits", 4, [from_string("XXXX"), from_string("ZZZZ")])]
    krow = []
    for name, nq, gens in codes:
        S = span(gens)
        N = commuting_with(gens, nq)
        outside = [v for v in N if v not in S]
        commute = all(omega(a, b, nq) == 0 for a, b in itertools.combinations(gens, 2))
        Pj = code_projector(gens, nq)
        singles = [from_string("I" * q + c + "I" * (nq - q - 1)) for q in range(nq) for c in "XYZ"]
        synd = [tuple(omega(e, g, nq) for g in gens) for e in singles]
        x_only_3 = sorted(v >> nq for v in outside if weight(v, nq) == 3 and v & ((1 << nq) - 1) == 0)
        krow.append({"code": name, "qubits": nq, "generators": len(gens), "generators_commute": bool(commute), "group_size": len(S),
                     "code_space_dimension": int(round(np.trace(Pj).real)), "projector_error": float(np.abs(Pj @ Pj - Pj).max()),
                     "group_weights": json.dumps(weight_table(S, nq)), "commuting_weights": json.dumps(weight_table(N, nq)),
                     "distance": min(weight(v, nq) for v in outside), "operators_of_that_weight": sum(1 for v in outside if weight(v, nq) == min(weight(u, nq) for u in outside)),
                     "one_qubit_errors": len(singles), "different_syndromes": len(set(synd)), "zero_syndromes": sum(1 for s in synd if not any(s)),
                     "weight_3_operators_of_X_alone": len(x_only_3),
                     "these_are_the_fano_lines": (sorted(x_only_3) == sorted(bits(l) for l in fano_lines)) if nq == 7 else None})
    write(krow, OUT / "codes.parquet")
    print(f"  codes: {[(k['code'], k['code_space_dimension'], k['distance'], k['group_weights'], k['commuting_weights'], k['different_syndromes']) for k in krow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. the Bloch sphere, the regular solids and the stabiliser states as designs
    Bv, Hv = [], []
    for _ in range(1000):
        z = rng.normal(size=4)
        z /= np.linalg.norm(z)
        a, b, c, d = z
        Bv.append(bloch(np.array([a + 1j * b, c + 1j * d])))
        Hv.append(hopf((a, b, c, -d), (0.0, 1.0, 0.0, 0.0)))
    Bv, Hv = np.array(Bv), np.array(Hv)
    O = np.linalg.lstsq(Hv, Bv, rcond=None)[0].T
    log["bloch_and_hopf"] = {"matrix": np.round(O, 12).tolist(), "orthogonality_error": float(np.abs(O @ O.T - np.eye(3)).max()),
                             "largest_residual": float(np.abs(Hv @ O.T - Bv).max()), "determinant": float(np.linalg.det(O))}
    drow = []
    for name in ("tetrahedron", "octahedron", "cube", "icosahedron", "dodecahedron"):
        Pts = coordinates(shapes[name]["shape"], 3)
        Pts = Pts - Pts.mean(axis=0)
        st = np.array([state_of(p) for p in Pts])
        pots = frame_potentials(st, 7)
        strength = 0
        while strength < 7 and abs(pots[strength] - 1 / (strength + 2)) < 1e-12:
            strength += 1
        extra = {}
        if name == "tetrahedron":
            G = np.abs(st.conj() @ st.T) ** 2
            extra = {"pairwise_overlaps": sorted({round(float(x), 12) for x in G[np.triu_indices(4, 1)]}),
                     "projector_sum_error": float(np.abs(sum(np.outer(s, s.conj()) for s in st) - 2 * np.eye(2)).max())}
        if name == "octahedron":
            extra = {"stabiliser_states_have_these_bloch_vectors": bool(np.abs(distance_print([bloch(s) for s in states[1]]) - distance_print(Pts)).max() < 1e-9)}
        drow.append({"states": f"corners of the {name} (stop 1)", "dimension": 2, "number": len(st), "frame_potentials_t_1_to_7": pots,
                     "design_values_t_1_to_7": [1 / math.comb(1 + t, t) for t in range(1, 8)], "strength": strength, "extra": json.dumps(extra)})
    for k in (2, 3):
        st = states[k]
        d = 1 << k
        pots = frame_potentials(st, 5)
        vals = [1 / math.comb(d + t - 1, t) for t in range(1, 6)]
        strength = 0
        while strength < 5 and abs(pots[strength] - vals[strength]) < 1e-12:
            strength += 1
        G = np.round(np.abs(st[0].conj() @ st[1:].T) ** 2, 9)
        extra = {"overlaps_from_the_first_state": {str(Fraction(float(v)).limit_denominator(16)): int((G == v).sum()) for v in sorted(set(G.tolist()), reverse=True)},
                 "excess_at_the_next_t": pots[strength] - vals[strength] if strength < 5 else None}
        drow.append({"states": f"stabiliser states of {k} qubits", "dimension": d, "number": len(st), "frame_potentials_t_1_to_7": pots + [None] * 2,
                     "design_values_t_1_to_7": vals + [None] * 2, "strength": strength, "extra": json.dumps(extra)})
    write(drow, OUT / "designs.parquet")
    log["stabiliser_states"] = {str(k): len(states[k]) for k in (1, 2, 3)}
    print(f"  Bloch and Hopf: {log['bloch_and_hopf']}; designs {[(d['states'], d['number'], d['strength']) for d in drow]} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
