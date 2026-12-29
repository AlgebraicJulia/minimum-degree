"""
Graphs, the six orderings compared in the paper, symbolic factorization, and the
generators used by the tests.

Every ordering is timed as follows: the working arrays are allocated and touched
before the clock starts, and the time covers selecting the dense rows (by AMD's rule, in
every code), copying the rest of the graph into the arrays, and computing the order. All
codes use 64-bit integers.
"""
module Bench

using SparseArrays, Random

export Graph, METHODS

const LIBAMDO = joinpath(@__DIR__, "..", "csrc", "libamdo.so")
const LIBMDO = joinpath(@__DIR__, "..", "csrc", "libmdo.so")
const LIBAMDNL = joinpath(@__DIR__, "..", "netlib", "libamdnl.so")
const LIBMMDO = joinpath(@__DIR__, "..", "csrc", "libmmdo.so")

# ---------------------------------------------------------------------------
# graphs: symmetric, simple, 1-based CSR
# ---------------------------------------------------------------------------

struct Graph
    n::Int
    xadj::Vector{Int}
    adjncy::Vector{Int}
end

nedges(g::Graph) = (g.xadj[end] - 1) ÷ 2

"Simple undirected graph on 1:n from an edge list (duplicates and loops dropped)."
function fromedges(n::Integer, I::AbstractVector{<:Integer}, J::AbstractVector{<:Integer})
    keep = I .!= J
    I2 = vcat(I[keep], J[keep]); J2 = vcat(J[keep], I[keep])
    A = sparse(I2, J2, true, n, n, (a, b) -> true)
    return Graph(n, Vector{Int}(A.colptr), Vector{Int}(A.rowval))
end

"Pattern of A + A', without the diagonal."
function fromsparse(A::SparseMatrixCSC)
    n = size(A, 1)
    I, J, _ = findnz(A)
    keep = I .!= J
    I = I[keep]; J = J[keep]
    B = sparse(vcat(I, J), vcat(J, I), true, n, n, (a, b) -> true)
    return Graph(n, Vector{Int}(B.colptr), Vector{Int}(B.rowval))
end

"Symmetric permutation: the i-th vertex of the result is vertex p[i] of g."
function permute(g::Graph, p::AbstractVector{<:Integer})
    pinv = invperm(p)
    n = g.n
    xadj = Vector{Int}(undef, n + 1); xadj[1] = 1
    for i in 1:n
        v = p[i]
        xadj[i+1] = xadj[i] + (g.xadj[v+1] - g.xadj[v])
    end
    adjncy = Vector{Int}(undef, length(g.adjncy))
    for i in 1:n
        v = p[i]; q = xadj[i]
        for r in g.xadj[v]:(g.xadj[v+1]-1)
            adjncy[q] = pinv[g.adjncy[r]]; q += 1
        end
        sort!(view(adjncy, xadj[i]:(xadj[i+1]-1)))
    end
    return Graph(n, xadj, adjncy)
end

# ---------------------------------------------------------------------------
# orderings: each returns (order, seconds); order[k] is the k-th pivot
# ---------------------------------------------------------------------------

"""
The C implementation (../c, built into csrc/libmdo.so): `external = true` is MED,
`false` is MD. With `exact = false`, the degrees are AMD's approximate degrees (MEDa, MDa), in
the same code. Timed by its driver as AMD is (see csrc/mdo.c).
"""
function mdc(g::Graph; external::Bool, exact::Bool = true, dense::Real = 10.0, mass::Bool = true,
             twin::Bool = false, compress::Bool = false)
    isfile(LIBMDO) || error("$LIBMDO not built: run `make build`")
    n = Int64(g.n)
    xadj0 = Vector{Int64}(g.xadj .- 1); adj0 = Vector{Int64}(g.adjncy .- 1)
    invp = zeros(Int64, n); sec = Ref(0.0)
    status = ccall((:mdo_order, LIBMDO), Cint,
        (Int64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, Cint, Cint, Cdouble, Cint, Cint, Cint, Ptr{Cdouble}),
        n, xadj0, adj0, invp, external, exact, Float64(dense), mass, twin, compress, sec)
    status == 0 || error("mdo_order failed (status $status)")
    return invperm(Vector{Int}(invp) .+ 1), sec[]
end

"SuiteSparse AMD 3.3.4: unmodified AMD_2 as amd_l2, 64-bit, default controls (dense < 0: only full rows are dense)."
function amd(g::Graph; dense::Real = 10.0)
    isfile(LIBAMDO) || error("$LIBAMDO not built: run `make build`")
    n = Int64(g.n)
    xadj0 = Vector{Int64}(g.xadj .- 1); adj0 = Vector{Int64}(g.adjncy .- 1)
    perm = zeros(Int64, n); sec = Ref(0.0)
    status = ccall((:amdo_order, LIBAMDO), Cint, (Int64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, Ptr{Cdouble}, Cdouble),
        n, xadj0, adj0, perm, sec, Float64(dense))
    status == 0 || error("amdo_order failed")
    return Vector{Int}(perm) .+ 1, sec[]
end

"Liu's MMD: GENMMD from SPARSPAK as translated to C in METIS 5.2.1, 64-bit, delta = 0, AMD's dense rows."
function mmd(g::Graph; delta::Integer = 0, dense::Real = 10.0)
    isfile(LIBMMDO) || error("$LIBMMDO not built: run `make build`")
    n = Int64(g.n)
    xadj0 = Vector{Int64}(g.xadj .- 1); adj0 = Vector{Int64}(g.adjncy .- 1)
    perm = zeros(Int64, n); sec = Ref(0.0)
    status = ccall((:mmdo_order, LIBMMDO), Cint, (Int64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, Ptr{Cdouble}, Int64, Cdouble),
        n, xadj0, adj0, perm, sec, Int64(delta), Float64(dense))
    status == 0 || error("mmdo_order failed")
    return Vector{Int}(perm) .+ 1, sec[]
end

"The netlib Fortran routines of Amestoy, Davis and Duff: which = 1 (AMDEXA), 2 (AMDTRU), AMD's dense rows."
function amdnl(g::Graph; which::Integer, dense::Real = 10.0)
    isfile(LIBAMDNL) || error("$LIBAMDNL not built: run `make build`")
    n = g.n
    xadj0 = Vector{Int64}(g.xadj .- 1); adj0 = Vector{Int64}(g.adjncy .- 1)
    perm = zeros(Int64, n); sec = Ref(0.0)
    status = ccall((:amdnl_order, LIBAMDNL), Cint, (Cint, Int64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, Ptr{Cdouble}, Cdouble),
        which, n, xadj0, adj0, perm, sec, Float64(dense))
    status == 0 || error("netlib routine $which not available (status $status): run `make build`")
    return perm .+ 1, sec[]
end

"""
The six codes, and MEDa and MDa (MED and MD with AMD's approximate degrees, in the same code).
Each takes `dense`, AMD's Control [AMD_DENSE]: rows of more than
max(16, dense √n) entries are set aside and ordered last (10 is AMD's default). AMD, MED and MD
(and MEDa, MDa) do this themselves (with negative `dense`, AMD sets aside only full rows and MED
and MD none);
AMDEXA, AMDTRU and MMD have no dense rows of their own, so their drivers do it as AMD does
(csrc/dense.h). MED and MD run with mass elimination, as AMD does, and, as AMD, neither merge the
vertices with the same closed neighborhood first nor detect false twins.
"""
const METHODS = Dict{String, Function}(
    "AMD"    => (g; dense = 10.0) -> amd(g; dense),
    "AMDEXA" => (g; dense = 10.0) -> amdnl(g; which = 1, dense),
    "AMDTRU" => (g; dense = 10.0) -> amdnl(g; which = 2, dense),
    "MED"    => (g; dense = 10.0) -> mdc(g; external = true, dense),
    "MD"     => (g; dense = 10.0) -> mdc(g; external = false, dense),
    "MEDa"   => (g; dense = 10.0) -> mdc(g; external = true, exact = false, dense),
    "MDa"    => (g; dense = 10.0) -> mdc(g; external = false, exact = false, dense),
    "MMD"    => (g; dense = 10.0) -> mmd(g; dense),
)

# ---------------------------------------------------------------------------
# symbolic factorization: |L| (strictly lower), operations, width
# ---------------------------------------------------------------------------

"The elimination tree of g permuted by `order`, by position (Liu's algorithm, path compression)."
function etree(g::Graph, order::AbstractVector{<:Integer}, pinv::AbstractVector{<:Integer})
    n = g.n
    parent = zeros(Int, n); ancestor = zeros(Int, n)
    @inbounds for k in 1:n
        v = order[k]
        for r in g.xadj[v]:(g.xadj[v+1]-1)
            j = pinv[g.adjncy[r]]
            j < k || continue
            while j != 0 && j < k
                jn = ancestor[j]; ancestor[j] = k
                jn == 0 && (parent[j] = k)
                j = jn
            end
        end
    end
    return parent
end

"""
The number of nonzeros below the diagonal in each column of L, by the algorithm of Gilbert, Ng
and Peyton (as in cs_counts of CSparse), in time nearly linear in the number of edges, not in |L|.
"""
function colcounts(g::Graph, order::AbstractVector{<:Integer}, pinv::AbstractVector{<:Integer},
                   parent::AbstractVector{Int})
    n = g.n
    # a postorder of the elimination tree
    head = zeros(Int, n); nxt = zeros(Int, n)
    @inbounds for j in n:-1:1
        p = parent[j]; p == 0 && continue
        nxt[j] = head[p]; head[p] = j
    end
    post = zeros(Int, n); stack = zeros(Int, n); k = 0
    @inbounds for r in 1:n
        parent[r] == 0 || continue
        top = 1; stack[1] = r
        while top > 0
            p = stack[top]; c = head[p]
            if c == 0
                top -= 1; k += 1; post[k] = p
            else
                head[p] = nxt[c]; top += 1; stack[top] = c
            end
        end
    end
    # first[j]: the postorder index of the first descendant of j; delta starts at 1 for leaves
    first = zeros(Int, n); delta = zeros(Int, n)
    @inbounds for k in 1:n
        j = post[k]
        delta[j] = first[j] == 0 ? 1 : 0
        while j != 0 && first[j] == 0
            first[j] = k; j = parent[j]
        end
    end
    maxfirst = zeros(Int, n); prevleaf = zeros(Int, n); ancestor = collect(1:n)
    @inbounds for k in 1:n
        j = post[k]
        parent[j] != 0 && (delta[parent[j]] -= 1)
        v = order[j]
        for r in g.xadj[v]:(g.xadj[v+1]-1)
            i = pinv[g.adjncy[r]]
            (i <= j || first[j] <= maxfirst[i]) && continue    # j is not a leaf of row subtree i
            maxfirst[i] = first[j]
            jprev = prevleaf[i]; prevleaf[i] = j
            delta[j] += 1
            if jprev != 0                                      # q = lca(jprev, j) accounts the overlap
                q = jprev
                while q != ancestor[q]; q = ancestor[q]; end
                s = jprev
                while s != q
                    sp = ancestor[s]; ancestor[s] = q; s = sp
                end
                delta[q] -= 1
            end
        end
        parent[j] != 0 && (ancestor[j] = parent[j])
    end
    @inbounds for j in 1:n                                     # children precede parents
        parent[j] != 0 && (delta[parent[j]] += delta[j])
    end
    delta .-= 1                                                # drop the diagonal
    return delta
end

function symbolic(g::Graph, order::AbstractVector{<:Integer})
    pinv = invperm(order)
    eta = colcounts(g, order, pinv, etree(g, order, pinv))
    nnzL = sum(eta)
    flops = sum(e -> e * (e + 3) / 2, eta)
    width = maximum(eta; init = 0)
    return (nnzL = nnzL, flops = flops, width = width)
end

# ---------------------------------------------------------------------------
# brute force: is `order` a minimum degree order of g?
# ---------------------------------------------------------------------------

function is_md_order(g::Graph, order::AbstractVector{<:Integer})
    n = g.n
    adj = [Set(g.adjncy[g.xadj[v]:(g.xadj[v+1]-1)]) for v in 1:n]
    live = trues(n)
    for k in 1:n
        q = order[k]
        dmin = minimum(length(adj[v]) for v in 1:n if live[v])
        length(adj[q]) == dmin || return false
        nb = collect(adj[q])
        for u in nb
            delete!(adj[u], q)
            for w in nb
                w != u && push!(adj[u], w)
            end
        end
        live[q] = false; empty!(adj[q])
    end
    return true
end

# ---------------------------------------------------------------------------
# generators
# ---------------------------------------------------------------------------

function grid2d(k::Integer)
    id(i, j) = (j - 1) * k + i
    I = Int[]; J = Int[]
    for j in 1:k, i in 1:k
        i < k && (push!(I, id(i, j)); push!(J, id(i + 1, j)))
        j < k && (push!(I, id(i, j)); push!(J, id(i, j + 1)))
    end
    return fromedges(k * k, I, J)
end

"Each vertex becomes d coupled unknowns (as in elasticity): the pattern of A ⊗ ones(d, d)."
function dofs(g::Graph, d::Integer)
    I = Int[]; J = Int[]
    for v in 1:g.n
        for a in 1:d, b in a+1:d
            push!(I, (v - 1) * d + a); push!(J, (v - 1) * d + b)
        end
        for r in g.xadj[v]:(g.xadj[v+1]-1)
            u = g.adjncy[r]
            u > v || continue
            for a in 1:d, b in 1:d
                push!(I, (v - 1) * d + a); push!(J, (u - 1) * d + b)
            end
        end
    end
    return fromedges(g.n * d, I, J)
end

"Erdős–Rényi graph with average degree `avg`."
function erdos(n::Integer, avg::Real; rng = MersenneTwister(2))
    m = round(Int, n * avg / 2)
    return fromedges(n, rand(rng, 1:n, m), rand(rng, 1:n, m))
end

"A few dense rows on a sparse random graph."
function dense_rows(n::Integer, avg::Real, nd::Integer, frac::Real; rng = MersenneTwister(6))
    g = erdos(n, avg; rng)
    I = Int[]; J = Int[]
    for v in 1:n, r in g.xadj[v]:(g.xadj[v+1]-1)
        push!(I, v); push!(J, g.adjncy[r])
    end
    for d in 1:nd, u in 1:n
        rand(rng) < frac && (push!(I, d); push!(J, u))
    end
    return fromedges(n, I, J)
end

end # module
