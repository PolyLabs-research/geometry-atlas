"""Diagnostics for docs/symmetry/exponent-law-all-report.md (reads, run after the verdicts).

1. E7 ringed at 1110100 and 0001011: ranks of the H-even gradient witnesses for t = 1..17 at equal ring values and at two random
   points of the face.
2. The types of J for those two ring sets.
3. The exact S (2m) for E8:10000100 and every failing classical ring set (eigen-coordinates iff proportional to 1).
Run: uv run python scripts/exponent_law_all_diag.py > data/symmetry/exponent_law_all_diag.log
"""
import sys, json, random
from fractions import Fraction as Fr
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import exponent_law_certify as E
import exponent_law_all as A
from ladder_predict import automorphisms
import pyarrow.parquet as pq
meta = {r["group"]: r for r in pq.read_table(__import__("pathlib").Path(__file__).resolve().parent.parent / "data/coxeter/groups.parquet").to_pylist()}

def setup(g):
    E.setfield(E.field_of(g)); row = meta[g]
    edges = [tuple(int(v) for v in e) for e in (json.loads(row["edges"]) if isinstance(row["edges"], str) else row["edges"])]
    rank = int(row["rank"]); C = E.gram(rank, edges); Gm = E.inverse(C)
    degrees = [int(x) for x in (json.loads(row["degrees"]) if isinstance(row["degrees"], str) else row["degrees"])]
    return rank, edges, C, Gm, degrees

def dims_at(g, bits, values, tmax):
    rank, edges, C, Gm, degrees = setup(g)
    R = [i for i, ch in enumerate(bits) if ch == "1"]
    orbs = A.witness_orbits(g, C)
    x0 = [E.K(values[R.index(i)]) if i in R else E.ZERO for i in range(rank)]
    gx0 = [sum((Gm[i][j] * x0[j] for j in range(rank)), E.ZERO) for i in range(rank)]
    degs = sorted({d for d in degrees if 2 <= d <= tmax + 1})
    wit = {}
    for O in orbs:
        acc = {d: [E.ZERO] * len(R) for d in degs}
        for y in O:
            s = sum((y[i] * gx0[i] for i in range(rank)), E.ZERO)
            pw, k = E.ONE, 0
            for d in degs:
                while k < d - 1:
                    pw = pw * s; k += 1
                for kk, i in enumerate(R):
                    acc[d][kk] = acc[d][kk] + pw * y[i]
        for d in degs:
            wit.setdefault(d - 1, []).append(acc[d])
    return [E.rank([v for tt in range(1, t + 1) for v in wit.get(tt, [])] or [[E.ZERO] * len(R)]) for t in range(1, tmax + 1)]

random.seed(3)
for g, bits in [("E7", "1110100"), ("E7", "0001011")]:
    nR = bits.count("1")
    print(g, bits, "uniform:", dims_at(g, bits, [Fr(1)] * nR, 17))
    for trial in range(2):
        vals = [Fr(random.randint(5, 40), random.randint(5, 40)) for _ in range(nR)]
        print("   random", [str(v) for v in vals], dims_at(g, bits, vals, 17))

# E8:10000100: is S (2m) proportional to (1,1) exactly?
rank, edges, C, Gm, degrees = setup("E8")
bits = "10000100"; R = [i for i, ch in enumerate(bits) if ch == "1"]; J = [i for i in range(rank) if i not in R]
x0 = [E.ONE if i in R else E.ZERO for i in range(rank)]
m = {i: len(E.orbit([x0[j] - x0[i] * 2 * C[i][j] for j in range(rank)], C, J)) for i in R}
S = E.inverse([[Gm[i][j] for j in R] for i in R])
v = [sum((S[a][b] * 2 * m[R[b]] for b in range(len(R))), E.ZERO) for a in range(len(R))]
print("E8:10000100 m =", m, " S(2m) =", v, " proportional to 1:", v[0] == v[1])

from ladder7_data import components, subtype
rank, edges, C, Gm, degrees = setup("E7")
print("E7 table edges:", edges)
for bits in ["1110100", "0001011"]:
    Jn = {i + 1 for i, ch in enumerate(bits) if ch == "0"}
    print(bits, "J =", sorted(Jn), "components:", [(sorted(c), subtype(c, edges)[0]) for c in components(Jn, edges)])
cases = ["A7:1010101", "A9:010010010", "B7:0010100", "B8:00100010", "B9:001000001", "B9:001001001", "D7:0010100", "D8:01000100",
         "D9:100000100", "D9:100100100", "D9:001000010", "D9:001000001", "E8:10000100", "B4:0101",
         "A7:1110111", "B4:0111", "B8:00101010", "D8:01010100"]
for case in cases:
    g, bits = case.split(":")
    rank, edges, C, Gm, _ = setup(g)
    R = [i for i, ch in enumerate(bits) if ch == "1"]; J = [i for i in range(rank) if i not in R]
    x0 = [E.ONE if i in R else E.ZERO for i in range(rank)]
    m = [len(E.orbit([x0[j] - x0[i] * 2 * C[i][j] for j in range(rank)], C, J)) for i in R]
    S = E.inverse([[Gm[i][j] for j in R] for i in R])
    v = [sum((S[a][b] * 2 * m[b] for b in range(len(R))), E.ZERO) for a in range(len(R))]
    print(f"{case:14s} m={m} S(2m)={[str(x) for x in v]} eigen-coordinates={all(x == v[0] for x in v)}")
