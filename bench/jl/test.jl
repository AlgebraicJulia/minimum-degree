# Correctness checks.
#   1. On random graphs, with and without dense rows and mass elimination: the C implementation
#      (through its benchmark driver) returns a permutation, and MD a minimum degree order of the
#      graph without its dense rows, which are set aside and ordered last (brute force).
#   2. On larger graphs, every code returns a permutation with the dense rows last, in the order
#      AMD gives them, and AMDEXA, AMDTRU and MMD, whose drivers set the dense rows aside, order
#      the rest as they order the graph without them.
using Random
include(joinpath(@__DIR__, "Bench.jl"))
using .Bench
const B = Bench

rng = MersenneTwister(21)
fail = Dict{String, Int}()
bad!(what) = (fail[what] = get(fail, what, 0) + 1)
isperm_(o, n) = sort(o) == 1:n

"The dense nodes, as the C implementation selects them: more than max(16, dense √n) neighbors (none if dense < 0)."
densenodes(g, dense) = dense < 0 ? Int[] :
    [v for v in 1:g.n if g.xadj[v+1] - g.xadj[v] > max(16.0, dense * sqrt(g.n))]

"The subgraph induced by the vertices `keep`, the i-th of which becomes vertex i."
function induced(g, keep)
    new = zeros(Int, g.n); new[keep] = 1:length(keep)
    I = Int[]; J = Int[]
    for v in keep, r in g.xadj[v]:(g.xadj[v+1]-1)
        w = g.adjncy[r]
        new[w] > 0 && (push!(I, new[v]); push!(J, new[w]))
    end
    return B.fromedges(length(keep), I, J)
end

ntrial = parse(Int, get(ENV, "TRIALS", "300"))
for trial in 1:ntrial
    n = rand(rng, 10:150); p = rand(rng, [0.03, 0.08, 0.2, 0.4])
    I = Int[]; J = Int[]
    for i in 1:n, j in i+1:n
        rand(rng) < p && (push!(I, i); push!(J, j))
    end
    g0 = B.fromedges(n, I, J)
    g = rand(rng) < 0.4 ? B.dofs(g0, rand(rng, 2:3)) : g0
    g = B.permute(g, randperm(rng, g.n))
    for external in (false, true), dense in (-1.0, 0.3, 10.0), mass in (false, true)
        local o
        try
            o, _ = B.mdc(g; external, dense, mass)
        catch e
            bad!("mdc failed (external=$external dense=$dense mass=$mass): $e"); continue
        end
        isperm_(o, g.n) || (bad!("mdc: not a permutation"); continue)
        # the dense nodes last, and exact for the graph without them
        if !external
            D = densenodes(g, dense); k = g.n - length(D)
            Set(o[k+1:end]) == Set(D) || bad!("MD: dense nodes not last (dense=$dense mass=$mass)")
            B.is_md_order(induced(g, o[1:k]), 1:k) ||
                bad!("MD not a minimum degree order without the dense nodes (dense=$dense mass=$mass)")
        end
    end
end
println("1. the C implementation on $ntrial random graphs: ", isempty(fail) ? "ok" : fail)

graphs = [("grid2d(100)", B.grid2d(100)), ("erdos(5000,30)", B.erdos(5000, 30)),
          ("dense_rows(3000,20,40,0.5)", B.dense_rows(3000, 20, 40, 0.5)),
          ("dofs(erdos(400,6),3)", B.dofs(B.erdos(400, 6), 3))]
for (name, g0) in graphs
    g = B.permute(g0, randperm(MersenneTwister(5), g0.n))
    D = densenodes(g, 10.0); k = g.n - length(D)
    keep = setdiff(1:g.n, D)
    h = induced(g, keep)
    for m in ("AMD", "AMDEXA", "AMDTRU", "MMD", "MED", "MD")
        o, _ = B.METHODS[m](g)
        isperm_(o, g.n) || (bad!("$m: not a permutation on $name"); continue)
        o[k+1:end] == D || bad!("$m: dense rows not last, in increasing order, on $name")
        if m in ("AMDEXA", "AMDTRU", "MMD")
            oh, _ = B.METHODS[m](h; dense = 1e9)
            keep[oh] == o[1:k] || bad!("$m: order without the dense rows differs on $name")
        end
    end
end
println("2. dense rows in every code: ", isempty(fail) ? "ok" : fail)

if isempty(fail)
    println("all tests passed")
else
    println("FAILURES: ", fail); exit(1)
end
