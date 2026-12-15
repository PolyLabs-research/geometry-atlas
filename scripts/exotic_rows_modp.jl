# Type B exotic Springer, proof attempt part 2, check D1 (docs/symmetry/exotic-proof-2-predictions.md, amendment A1).
# The exotic Lusztig-Shoji decomposition of scripts/exotic_rows.jl, computed mod p = 2^31 - 1:
#   - Chevie's exact integer matrix M (as in exotic_rows.jl) is evaluated at many values a of q in F_p;
#   - at each a the same block decomposition M = P L P^t (P block lower unitriangular, L block diagonal, Chevie's blocks in Chevie's
#     order) is computed by block elimination; an a where a diagonal block is singular is skipped;
#   - each entry R[i, j] = q^{b_j} P[j, i] (Chevie's bigcell_decomposition(M, blocks)[3][i, j] times q^{b_j}) is interpolated as a
#     Laurent polynomial with exponents in [-20, n^2 + 20] and checked at 30 further values of a;
#   - coefficients are lifted to the integers of least absolute value.
# Validation: for n <= NVAL every entry is compared with Chevie's exact (Int128) result.
# Output: for every n, the rows (∅; ν) as in data/symmetry/exotic_rows.json, plus the checks.
# Run: JULIA_DEPOT_PATH=~/.local/opt/julia/depot julia scripts/exotic_rows_modp.jl OUT.json NMAX NVAL [at1 | allrows | selrows SEL.json NMIN]
# (with selrows, for docs/symmetry/typeD-5-predictions.md: only n = NMIN..NMAX, and only the graded rows listed in SEL.json as
#  {"B<n>": [[lambda, mu], ...]}, written under "selected" with keys "lambda|mu", parts comma-separated)
# (with at1: also every row at q = 1 and the fake degrees' lowest coefficients, for docs/symmetry/exotic-proof-3-predictions.md)
using Chevie, JSON

const PR = Int64(2147483647)
const WIN = 20          # exponent window [-WIN, n^2 + WIN]
const NCHECK = 30       # extra values of q used only for checking

@inline mulm(a::Int64, b::Int64) = (a * b) % PR
@inline addm(a::Int64, b::Int64) = (s = a + b; s >= PR ? s - PR : s)
@inline subm(a::Int64, b::Int64) = (s = a - b; s < 0 ? s + PR : s)
function powm(a::Int64, e::Integer)
    e < 0 && return powm(invm(a), -e)
    r = Int64(1); x = mod(a, PR)
    while e > 0
        isodd(e) && (r = mulm(r, x))
        x = mulm(x, x); e >>= 1
    end
    r
end
invm(a::Int64) = (iszero(mod(a, PR)) && error("inverse of 0 mod p"); powm(a, PR - 2))

function evalm(p, a::Int64)
    iszero(p) && return Int64(0)
    s = Int64(0)
    for c in Iterators.reverse(p.c)
        s = addm(mulm(s, a), Int64(mod(c, PR)))
    end
    mulm(s, powm(a, p.v))
end

function matmul_modp(A::AbstractMatrix{Int64}, B::AbstractMatrix{Int64})
    m, k = size(A); k2, n = size(B); @assert k == k2
    C = zeros(Int64, m, n)
    @inbounds for j in 1:n, l in 1:k
        b = B[l, j]
        iszero(b) && continue
        for i in 1:m
            C[i, j] = (C[i, j] + A[i, l] * b) % PR
        end
    end
    C
end

# inverse mod p by Gauss-Jordan; nothing if singular
function invmat_modp(D::AbstractMatrix{Int64})
    s = size(D, 1)
    A = zeros(Int64, s, 2s)
    A[:, 1:s] .= D
    for i in 1:s; A[i, s + i] = 1; end
    for c in 1:s
        r = findfirst(r -> !iszero(A[r, c]), c:s)
        r === nothing && return nothing
        r += c - 1
        if r != c; A[[c, r], :] = A[[r, c], :]; end
        iv = invm(A[c, c])
        for k in 1:2s; A[c, k] = mulm(A[c, k], iv); end
        for r2 in 1:s
            (r2 == c || iszero(A[r2, c])) && continue
            f = A[r2, c]
            for k in 1:2s; A[r2, k] = subm(A[r2, k], mulm(f, A[c, k])); end
        end
    end
    A[:, s+1:2s]
end

# block elimination of a symmetric matrix (block-permuted order); returns P lower block unitriangular or nothing
function ldl_modp(A::Matrix{Int64}, bounds::Vector{UnitRange{Int}})
    N = size(A, 1)
    S = copy(A)
    Pl = zeros(Int64, N, N)
    for i in 1:N; Pl[i, i] = 1; end
    for J in bounds
        e = last(J)
        Dinv = invmat_modp(view(S, J, J))
        Dinv === nothing && return nothing
        e == N && break
        rest = e+1:N
        PJ = matmul_modp(view(S, rest, J), Dinv)
        Pl[rest, J] .= PJ
        upd = matmul_modp(PJ, view(S, J, rest))
        @inbounds for c in 1:length(rest), r in 1:length(rest)
            S[e + r, e + c] = subm(S[e + r, e + c], upd[r, c])
        end
    end
    Pl
end

lift(c::Int64) = c > PR ÷ 2 ? c - PR : c
coeffs(p) = (iszero(p) ? Int[] : vcat(zeros(Int, max(p.v, 0)), [Int(c) for c in p.c]))
function trim(v)
    k = findlast(!iszero, v)
    k === nothing ? Int[] : v[1:k]
end

out = Dict{String,Any}()
q = Pol()
nmax = parse(Int, ARGS[2]); nval = parse(Int, ARGS[3])
mode = length(ARGS) >= 4 ? ARGS[4] : ""
sel = mode == "selrows" ? JSON.parsefile(ARGS[5]) : nothing
nmin = mode == "selrows" && length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 3
for n in nmin:nmax
    t0 = time()
    W = coxgroup(:B, n)
    f = fakedegrees(W, q)
    b = [iszero(x) ? 0 : x.v for x in f]
    k = charinfo(W).positionDet
    params = charinfo(W).charparams
    N = length(f)
    blocks = collectby(-b, collect(1:N))
    M = [q^(-b[i] - b[j]) * sum(f .* Chevie.Ucl.decompose_tensor(W, i, j, k)) for i in 1:N, j in 1:N]
    @assert M == permutedims(M)
    @assert all(p -> iszero(p) || all(c -> abs(c) < 2^40, p.c), M)          # far from Int64 overflow
    tM = time() - t0
    perm = reduce(vcat, blocks)
    pos = invperm(perm)
    bounds = UnitRange{Int}[]
    s = 0
    for B in blocks; push!(bounds, s+1:s+length(B)); s += length(B); end
    Mp = M[perm, perm]
    U = n^2 + 2WIN + 1
    need = U + NCHECK
    pts = Int64[]
    vals = zeros(Int64, need, N * N)          # column (i - 1) * N + j holds R[i, j] at each accepted point
    skipped = Int64[]
    a = Int64(1)
    while length(pts) < need
        a += 1
        A = [evalm(p, a) for p in Mp]
        Pl = ldl_modp(A, bounds)
        if Pl === nothing; push!(skipped, a); continue; end
        push!(pts, a)
        r = length(pts)
        ab = [powm(a, b[j] + WIN) for j in 1:N]                        # a^{WIN} a^{b_j}
        @inbounds for i in 1:N, j in 1:N
            vals[r, (i - 1) * N + j] = mulm(ab[j], Pl[pos[j], pos[i]])
        end
    end
    tE = time() - t0
    V = [powm(pts[r], m - 1) for r in 1:U, m in 1:U]
    Vinv = invmat_modp(V)
    C = matmul_modp(Vinv, view(vals, 1:U, :))                         # coefficients of a^{WIN} R(a), degrees 0..U-1
    # checks at the extra points
    bad_check = 0
    Vc = [powm(pts[U + r], m - 1) for r in 1:NCHECK, m in 1:U]
    Cc = matmul_modp(Vc, C)
    for idx in 1:N*N, r in 1:NCHECK
        Cc[r, idx] == vals[U + r, idx] || (bad_check += 1)
    end
    # lift
    R = Dict{Tuple{Int,Int},Vector{Int}}()
    neg_or_lowexp = 0; maxc = 0
    for i in 1:N, j in 1:N
        c = lift.(C[:, (i - 1) * N + j])                               # exponent e = m - 1 - WIN
        any(!iszero, c[1:WIN]) && (neg_or_lowexp += 1)
        any(x -> x < 0, c) && (neg_or_lowexp += 1)
        maxc = max(maxc, maximum(abs.(c)))
        R[(i, j)] = trim(c[WIN+1:end])
    end
    nonneg = neg_or_lowexp == 0
    rec = Dict{String,Any}("characters" => N, "points_used" => length(pts), "skipped_points" => skipped,
                           "check_failures" => bad_check, "entries_negative_or_negative_exponent" => neg_or_lowexp,
                           "max_abs_coefficient" => maxc, "seconds_matrix" => round(tM, digits=1),
                           "seconds_total" => 0.0)
    # validation against Chevie's exact result
    if n <= nval
        Mx = map(p -> iszero(p) ? zero(Pol{Int128}) : Pol(Int128.(p.c), p.v), M)
        P3 = bigcell_decomposition(Mx, blocks)[3]
        agree = 0; disagree = 0; firstbad = Any[]
        for i in 1:N, j in 1:N
            ex = trim(vcat(zeros(Int, b[j]), coeffs(P3[i, j])))
            if ex == R[(i, j)]; agree += 1
            else disagree += 1; length(firstbad) < 3 && push!(firstbad, (i, j, ex, R[(i, j)]))
            end
        end
        rec["validation"] = Dict("entries" => N * N, "agree" => agree, "disagree" => disagree, "first_disagreements" => firstbad)
    end
    bip = [ [collect(Int, p[1][1]), collect(Int, p[1][2])] for p in params ]
    rows = Dict{String,Any}()
    for i in 1:N
        isempty(bip[i][1]) || continue
        rows[join(bip[i][2], ",")] = [R[(i, j)] for j in 1:N]
    end
    rec["seconds_total"] = round(time() - t0, digits=1)
    out["B$n"] = Dict("params" => bip, "b" => b, "rows" => rows, "polynomial_nonneg" => nonneg, "record" => rec)
    if length(ARGS) >= 4 && ARGS[4] == "allrows"      # type D stage 3: every graded row (orbit i: list over characters j)
        out["B$n"]["graded"] = [[R[(i, j)] for j in 1:N] for i in 1:N]
    end
    if length(ARGS) >= 4 && ARGS[4] == "at1"          # part 3 (M1, M3): every row at q = 1, and the fake degrees' lowest coefficients
        out["B$n"]["at1"] = [[sum(R[(i, j)]) for j in 1:N] for i in 1:N]      # row i = orbit, column j = character: K~_{j,i}(1)
        out["B$n"]["fake_lowest"] = [iszero(x) ? 0 : Int(x.c[1]) for x in f]
    end
    if mode == "selrows" && haskey(sel, "B$n")       # type D stage 5: only the rows asked for
        want = Set([(Int.(x[1]), Int.(x[2])) for x in sel["B$n"]])
        selected = Dict{String,Any}()
        for i in 1:N
            (bip[i][1], bip[i][2]) in want || continue
            selected[join(bip[i][1], ",") * "|" * join(bip[i][2], ",")] = [R[(i, j)] for j in 1:N]
        end
        out["B$n"]["selected"] = selected
        out["B$n"]["selected_missing"] = length(want) - length(selected)
    end
    v = get(rec, "validation", nothing)
    println("B$n: $N characters, $(length(pts)) points ($(length(skipped)) skipped), check failures $bad_check, ",
            "nonneg polynomial: $nonneg, max |coeff| $maxc",
            v === nothing ? "" : ", exact comparison $(v["agree"])/$(v["entries"]) agree",
            ", $(rec["seconds_total"])s (matrix $(rec["seconds_matrix"])s, evaluation $(round(tE, digits=1))s)"); flush(stdout)
    open(ARGS[1], "w") do io; JSON.print(io, out); end
end
