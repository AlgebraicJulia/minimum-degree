# The tables: the six codes, and MEDa and MDa, on the matrices of a test set.
#
#   julia --project=. jl/run_table.jl OUT.jsonl SET
#
# SET is small, large or hollinger (jl/small.txt, large.txt, hollinger.txt). Each matrix is ordered after random
# symmetric permutations (21 for the first and third sets, except GUPTA1, and 5 for the second; seeds 1001,
# 1002, ...), and every code orders the same permutations. A code slower than LIMIT seconds on a
# matrix runs only once on it. Environment: METHODS (comma-separated, default all eight), LIMIT
# (default 30), REPS (overrides the number of permutations), MATRICES (comma-separated
# Group/name of the set, replaces the set's list), DENSE (AMD's dense-row parameter, for every
# code; default 10), SSMC_DATA, SSMC_URL.
using Random, Printf, JSON3
include(joinpath(@__DIR__, "Bench.jl"))
using .Bench
const B = Bench
include(joinpath(@__DIR__, "matrices.jl"))

out, set = ARGS[1], ARGS[2]
mats, nrep = SETS[set]
haskey(ENV, "MATRICES") && (mats = String.(split(ENV["MATRICES"], ",")))
meth = String.(split(get(ENV, "METHODS", "AMD,AMDEXA,AMDTRU,MMD,MED,MD,MEDa,MDa"), ","))
const LIMIT = parse(Float64, get(ENV, "LIMIT", "30"))
const DENSE = parse(Float64, get(ENV, "DENSE", "10"))

let g = B.grid2d(30)          # compile
    for m in meth; B.METHODS[m](g); end
end

open(out, "w") do io
    for name in mats
        reps = parse(Int, get(ENV, "REPS", string(get(REPS, name, nrep))))
        g0 = loadgraph(name)
        @printf("%-24s n=%d m=%d\n", name, g0.n, B.nedges(g0)); flush(stdout)
        slow = Set{String}()
        for r in 1:reps
            g = B.permute(g0, randperm(MersenneTwister(1000 + r), g0.n))
            for m in meth
                m in slow && continue
                GC.gc()
                o, t = B.METHODS[m](g; dense = DENSE)
                s = B.symbolic(g, o)
                rec = (graph = name, n = g.n, m = B.nedges(g), method = m, rep = r, dense = DENSE,
                       time = t, nnzL = s.nnzL, flops = s.flops, width = s.width)
                JSON3.write(io, rec); println(io); flush(io)
                @printf("   rep %2d %-7s %9.3f s  |L| = %d\n", r, m, t, s.nnzL); flush(stdout)
                t > LIMIT && push!(slow, m)
            end
        end
    end
end
