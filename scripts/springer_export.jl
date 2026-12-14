# The ladder, stage 4, theory side (docs/symmetry/ladder4-predictions.md).
# For every catalogue construction of a Weyl group: the class of the regular unipotent of its Levi L_J (Chevie's Bala-Carter
# labels and standard_parabolic_class), its Springer-fibre dimension and component group, and the graded multiplicity of every
# irreducible character in H*(B_u)^{A(u)}: q^{dimB(chi)} * P_{chi,(u,1)}(q) from Chevie's ICC table (principal series, trivial
# local system of A(u)). B_n is done as SO(2n+1) (:B) and Sp(2n) (:C), F4 in both orientations. Conventions checked on A3 against
# Kostka-Foulkes polynomials (stage 3).
# Needs Julia (1.13.5 used) with Chevie.jl (0.1.16) and JSON.jl. Input: a JSON {group: [ring strings]} built from
# data/symmetry/ladder_predicted.json (see docs/symmetry/ladder4-report.md). Run:
#   julia scripts/springer_export.jl needed.json data/symmetry/springer_predicted.json
# Theory side only: for each catalogue construction, the class of the regular unipotent of its Levi and the graded
# multiplicities of every W-irreducible in H*(B_u)^{A(u)} (principal series, trivial local system), from Chevie's ICC table.
using Chevie, JSON
needed = JSON.parsefile(ARGS[1]); out = Dict{String,Any}()
function cat2chevie(kind, n, k)          # catalogue node -> Chevie node
    kind == :A && return k
    kind in (:B, :C, :F) && return k
    kind == :D && return k <= n - 2 ? n + 1 - k : (k == n - 1 ? 1 : 2)
    kind == :E && return k == 1 ? 1 : (k == n ? 2 : k + 1)
end
coeffs(p) = (iszero(p) ? Int[] : vcat(zeros(Int, p.v), collect(p.c)))
function trivial_index(G)                 # index of the trivial character of the component group A(u)
    n = try length(G) catch; 1 end
    n == 1 && return 1
    ct = CharTable(G)
    findfirst(i -> all(x -> x == 1, ct.irr[i, :]), 1:size(ct.irr, 1))
end
for (g, rings) in needed
    kind = Symbol(g[1]); n = parse(Int, g[2:end])
    variants = kind == :B ? [(:B, "SO"), (:C, "Sp")] : kind == :F ? [(:F, "F4"), (:F, "F4flip")] : [(kind, string(kind))]
    for (t, label) in variants
        W = coxgroup(t, n); uc = UnipotentClasses(W); ic = ICCTable(uc); ct = CharTable(W)
        ls = uc.springerseries[1][:locsys]; dB = ic.dimBu
        degs = [Int(x) for x in ct.irr[:, 1]]
        rec = Dict{String,Any}("charnames" => ct.charnames, "degrees" => degs, "order" => length(W), "shapes" => Dict{String,Any}())
        for r in rings
            R = [k for (k, ch) in enumerate(r) if ch == '1']
            label == "F4flip" && (R = [n + 1 - k for k in R])
            Jc = sort([cat2chevie(kind, n, k) for k in 1:n if !(k in R)])
            cls = standard_parabolic_class(W, Jc); cls = Set(sort.(collect.(cls)))
            hits = [i for (i, c) in enumerate(uc.classes) if all(x -> x > 0, c.balacarter) && sort(collect(Int, c.balacarter)) in cls]
            length(hits) == 1 || error("class match failed for $g $label $r: $hits")
            c = hits[1]; phi = trivial_index(uc.classes[c].Au); i0 = findfirst(==([c, phi]), ls)
            grad = [vcat(zeros(Int, dB[j]), coeffs(ic.scalar[i0, j])) for j in 1:length(ls)]
            L = maximum(length.(grad)); hil = zeros(Int, L)
            for j in 1:length(ls), (k, a) in enumerate(grad[j]); hil[k] += degs[j] * a; end
            rec["shapes"][r] = Dict("J_chevie" => Jc, "class" => uc.classes[c].name, "dimBu" => uc.classes[c].dimBu,
                "Au" => string(uc.classes[c].Au), "graded" => grad, "hilbert_invariant" => hil,
                "index" => div(length(W), isempty(Jc) ? 1 : length(reflection_subgroup(W, Jc))))
        end
        out[g * ":" * label] = rec
        println(g, " ", label, ": ", length(rings), " shapes, classes ", length(uc.classes)); flush(stdout)
    end
end
open(ARGS[2], "w") do f; JSON.print(f, out); end
