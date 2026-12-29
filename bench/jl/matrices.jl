# The three test sets (small.txt, large.txt and hollinger.txt), and how their matrices are downloaded and read.
#
# Matrices come from the SuiteSparse Matrix Collection (https://sparse.tamu.edu) and are
# cached in $SSMC_DATA (default data) as Group/name/name.mtx, so a matrix is
# downloaded the first time it is used. Unsymmetric matrices with a zero on the diagonal
# are first permuted to a zero-free diagonal by a maximum transversal (SuiteSparse BTF's
# maxtrans, the algorithm of MC21 used in [ADD96, §6.1]); the pattern of A + A' is ordered.
using SparseArrays, MatrixMarket, Downloads, SuiteSparse_jll

const DATA = abspath(get(ENV, "SSMC_DATA", joinpath(@__DIR__, "..", "data")))
# SSMC_URL lists the sources, tried in order: SuiteSparse, then the copy of the collection at the
# University of Florida, frozen in June 2015, which still served the files while sparse.tamu.edu was
# offline (October 2026). It holds every matrix used here except VLSI/stokes (added in 2018).
const SSMC_URLS = split(get(ENV, "SSMC_URL",
    "https://sparse.tamu.edu/MM https://www.cise.ufl.edu/research/sparse/MM"))

"Download `path` (Group/name.tar.gz) to `dest` from the first source in SSMC_URLS that serves it."
function download_ssmc(path, dest)
    for (i, base) in enumerate(SSMC_URLS)
        url = "$base/$path"
        println("downloading $url"); flush(stdout)
        try
            return Downloads.download(url, dest)
        catch e
            rm(dest; force = true)
            i == length(SSMC_URLS) && rethrow()
            println("  failed: ", first(split(sprint(showerror, e), '\n'))); flush(stdout)
        end
    end
end

"The matrices listed in `file` (first column), in order; lines starting with # are skipped."
readlist(file) = [String(first(split(l, '\t'))) for l in eachline(joinpath(@__DIR__, file))
                  if !isempty(strip(l)) && !startswith(l, "#")]

# set => (matrices, random permutations per matrix), and the matrices that get fewer
const SETS = Dict("small" => (readlist("small.txt"), 21), "large" => (readlist("large.txt"), 5),
                  "hollinger" => (readlist("hollinger.txt"), 21))
const REPS = Dict("Gupta/gupta1" => 5)

# the matrices of large.txt with more than 5e7 entries, read by the streaming parser of largeio.jl
const CACHED = Set(String(first(split(l, '\t'))) for l in eachline(joinpath(@__DIR__, "large.txt"))
                   if !isempty(strip(l)) && !startswith(l, "#") && parse(Int, split(l, '\t')[3]) > 50_000_000)

"Path of the Matrix Market file of `name` (Group/name), downloading it if needed."
function fetch(name)
    group, base = split(name, "/")
    dir = joinpath(DATA, group); mkpath(dir)
    mtx = joinpath(dir, base, base * ".mtx")
    if !isfile(mtx)
        tgz = joinpath(dir, base * ".tar.gz")
        download_ssmc("$group/$base.tar.gz", tgz)
        run(`tar -xzf $tgz -C $dir`)
        rm(tgz)
        isfile(mtx) || error("$tgz did not contain $base/$base.mtx")
    end
    return mtx
end

"`A` with its rows permuted to a zero-free diagonal (a maximum transversal: see `maxtrans`)."
transversal(A::SparseMatrixCSC) = A[maxtrans(size(A, 1), A.colptr, A.rowval), :]

include(joinpath(@__DIR__, "largeio.jl"))

"The graph of the matrix `name` (Group/name); the largest are read through their binary cache."
function loadgraph(name)
    name in CACHED && return readbin(fetch_large(name))
    A = MatrixMarket.mmread(fetch(name))
    A = SparseMatrixCSC{Float64, Int}(A .!= 0)
    if A != A' && any(i -> A[i, i] == 0, 1:size(A, 1))
        A = transversal(A)
    end
    return Bench.fromsparse(A)
end
