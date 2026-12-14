# Type B and Kato's exotic Springer theory, theory side (docs/symmetry/exotic-predictions.md).
# For W(B_n), n = 3..8: the Lusztig-Shoji decomposition tP L P = Omega exactly as in Chevie's ICCTable (src/Ucl.jl), but with one
# series holding every character, each character's b-value its fake degree's lowest degree, and blocks grouped by b-value.
# Exports, for every character (orbit) i: the graded multiplicity of every character j in H* of the fibre over orbit i,
# q^{b_j} P[i, j] (stage 4's formula), its Hilbert series, and whether every entry of P is a polynomial with nonnegative
# integer coefficients.
# Run (Julia 1.13.5, Chevie.jl 0.1.16, JSON.jl):
#   JULIA_DEPOT_PATH=~/.local/opt/julia/depot julia scripts/exotic_springer.jl data/symmetry/exotic_springer.json
using Chevie, JSON
coeffs(p) = (iszero(p) ? Int[] : vcat(zeros(Int, max(p.v, 0)), [isinteger(c) ? Int(c) : float(c) for c in p.c]))
out = Dict{String,Any}()
q = Pol()
for n in 3:8
    t0 = time()
    W = coxgroup(:B, n)
    ct = CharTable(W)
    f = fakedegrees(W, q)
    b = [iszero(x) ? 0 : x.v for x in f]
    k = charinfo(W).positionDet
    N = length(f)
    blocks = collectby(-b, collect(1:N))
    M = [q^(-b[i] - b[j]) * sum(f .* Chevie.Ucl.decompose_tensor(W, i, j, k)) for i in 1:N, j in 1:N]
    tbl = bigcell_decomposition(M, blocks)
    P = tbl[3]
    ok = true
    for i in 1:N, j in 1:N
        p = P[i, j]
        iszero(p) && continue
        (p.v < 0 || any(c -> c < 0 || !isinteger(c), p.c)) && (ok = false)
    end
    degs = [Int(x) for x in ct.irr[:, 1]]
    grad = [[vcat(zeros(Int, b[j]), coeffs(P[i, j])) for j in 1:N] for i in 1:N]
    hil = Vector{Vector{Int}}()
    for i in 1:N
        L = maximum(length.(grad[i])); h = zeros(Int, L)
        for j in 1:N, (d, a) in enumerate(grad[i][j]); h[d] += degs[j] * a; end
        push!(hil, h)
    end
    out["B$n"] = Dict("charnames" => ct.charnames, "degrees" => degs, "b" => b, "fake" => [coeffs(x) for x in f],
                      "graded" => grad, "hilbert" => hil, "polynomial_nonneg" => ok, "positionDet" => k)
    println("B$n: $N characters, P polynomial with nonnegative coefficients: $ok, $(round(time() - t0, digits=1))s"); flush(stdout)
end
open(ARGS[1], "w") do io; JSON.print(io, out); end

# Class data for the direct character test (docs/symmetry/exotic-predictions-2.md): class names, sizes, character values.
if length(ARGS) >= 2
    cls = Dict{String,Any}()
    for n in 3:6
        W = coxgroup(:B, n); ct = CharTable(W)
        cls["B$n"] = Dict("classnames" => ct.classnames, "centralizers" => [Int(x) for x in ct.centralizers],
                          "order" => length(W), "irr" => [[Int(ct.irr[i, j]) for j in 1:size(ct.irr, 2)] for i in 1:size(ct.irr, 1)],
                          "charnames" => ct.charnames)
    end
    open(ARGS[2], "w") do io; JSON.print(io, cls); end
end
