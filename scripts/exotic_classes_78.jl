# Type D stage 3 (docs/symmetry/typeD-3-predictions.md): class data of W(B_7) and W(B_8) from Chevie, in the format of
# data/symmetry/exotic_classes.json (class names a.b = positive cycles a, negative cycles b).
# Run: JULIA_DEPOT_PATH=~/.local/opt/julia/depot julia scripts/exotic_classes_78.jl data/symmetry/exotic_classes_78.json
using Chevie, JSON
cls = Dict{String,Any}()
for n in 7:8
    W = coxgroup(:B, n); ct = CharTable(W)
    cls["B$n"] = Dict("classnames" => ct.classnames, "centralizers" => [Int(x) for x in ct.centralizers],
                      "order" => length(W), "irr" => [[Int(ct.irr[i, j]) for j in 1:size(ct.irr, 2)] for i in 1:size(ct.irr, 1)],
                      "charnames" => ct.charnames)
end
open(ARGS[1], "w") do io; JSON.print(io, cls); end
