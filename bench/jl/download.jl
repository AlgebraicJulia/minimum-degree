# Download the matrices ahead of time: the first test set by default, or SET ... (small, large).
# The largest matrices are only downloaded here; they are converted on first use (it needs memory).
# A matrix that cannot be downloaded is reported at the end, after the others.
#
#   julia --project=. jl/download.jl [SET ...]
include(joinpath(@__DIR__, "Bench.jl"))
using .Bench
include(joinpath(@__DIR__, "matrices.jl"))

sets = isempty(ARGS) ? ["small"] : ARGS
failed = String[]
for set in sets, name in SETS[set][1]
    try
        println(name in CACHED ? fetch_large(name; convert = false) : fetch(name))
    catch e
        e isa InterruptException && rethrow()
        println("could not download $name: ", first(split(sprint(showerror, e), '\n')))
        push!(failed, name)
    end
    flush(stdout)
end
isempty(failed) || (println("\nnot downloaded: ", join(failed, ", ")); exit(1))
