# Type B exotic Springer, proof attempt (docs/symmetry/exotic-proof-predictions.md), theory side of check C2.
# For W(B_n), n = 3..10: the exotic Lusztig-Shoji solution exactly as in scripts/exotic_springer.jl, and for every orbit (∅; ν)
# its row: the graded multiplicity q^{b_j} P[(∅;ν), j] of every character j, keyed by Chevie's character parameters (pairs of
# partitions [λ, μ]).
# Run: JULIA_DEPOT_PATH=~/.local/opt/julia/depot julia scripts/exotic_rows.jl data/symmetry/exotic_rows.json
using Chevie, JSON
coeffs(p) = (iszero(p) ? Int[] : vcat(zeros(Int, max(p.v, 0)), [isinteger(c) ? Int(c) : float(c) for c in p.c]))   # Int(BigInt) throws on overflow
out = Dict{String,Any}()
q = Pol()
nmax = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 10
for n in 3:nmax
    t0 = time()
    W = coxgroup(:B, n)
    f = fakedegrees(W, q)
    b = [iszero(x) ? 0 : x.v for x in f]
    k = charinfo(W).positionDet
    params = charinfo(W).charparams
    N = length(f)
    blocks = collectby(-b, collect(1:N))
    M = [q^(-b[i] - b[j]) * sum(f .* Chevie.Ucl.decompose_tensor(W, i, j, k)) for i in 1:N, j in 1:N]
    M = map(p -> iszero(p) ? zero(Pol{Int128}) : Pol(Int128.(p.c), p.v), M)     # Int128: B9 overflows Int64; BigInt runs out of memory
    P = bigcell_decomposition(M, blocks)[3]
    ok = all(iszero(P[i, j]) || (P[i, j].v >= 0 && all(c -> c >= 0 && isinteger(c), P[i, j].c)) for i in 1:N, j in 1:N)
    bip = [ [collect(Int, p[1][1]), collect(Int, p[1][2])] for p in params ]
    rows = Dict{String,Any}()
    for i in 1:N
        isempty(bip[i][1]) || continue
        rows[join(bip[i][2], ",")] = [vcat(zeros(Int, b[j]), coeffs(P[i, j])) for j in 1:N]
    end
    out["B$n"] = Dict("params" => bip, "b" => b, "rows" => rows, "polynomial_nonneg" => ok)
    println("B$n: $N characters, $(length(rows)) rows (∅;ν), nonneg polynomial: $ok, $(round(time() - t0, digits=1))s"); flush(stdout)
    open(ARGS[1], "w") do io; JSON.print(io, out); end
end
