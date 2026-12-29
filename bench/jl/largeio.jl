# Reading the largest matrices of the second test set: they have more than 5e7 entries (up to
# 8*10^8), so they are read by a streaming parser that keeps only the pattern, and cached as a
# binary graph (the pattern of A + A' without the diagonal, after the same transversal as the other
# matrices), so that each is parsed once. The other matrices keep the reader in matrices.jl.
#
# Sources: SuiteSparse (Group/name), and the M3E collection of C. Janna
# (https://www.dmsa.unipd.it/~janna/Matrices/, group M3E), which offers some matrices only as
# coordinate text, gzip or bzip2 compressed, or in tar.bz2 archives. Their row counts, as the
# collection lists them, are checked after reading.

const M3E_URL = get(ENV, "M3E_URL", "https://www.dmsa.unipd.it/~janna/Matrices")
const M3E = Dict(   # name => (file, number of rows)
    "Cube5317k" => ("Cube5317k.coo.gz", 5_317_443),
    "guenda11m" => ("guenda11m.tar.bz2", 11_452_398),
    "agg14m" => ("agg14m.tar.bz2", 14_106_408),
    "rtanis44m" => ("rtanis44m.coo.bz2", 44_798_517))

binpath(name) = joinpath(DATA, split(name, "/")[1], split(name, "/")[2] * ".bin")

# ---------------------------------------------------------------------------- the parser

"Is the numeric token `t` (bytes) zero? True if it has no nonzero digit before any exponent."
function iszero_token(buf, a, b)
    for k in a:b
        c = buf[k]
        (c == UInt8('e') || c == UInt8('E') || c == UInt8('d') || c == UInt8('D')) && return true
        UInt8('1') <= c <= UInt8('9') && return false
    end
    return true
end

"""
Parse coordinate lines `i j [value ...]` from `io`, skipping blank lines and lines that start
with '%' or '#'. Calls `entry(i, j, nonzero)` for each line, and `first(tokens)` with the integer
tokens of the first line (to detect a header). Values are only tested for zero.
"""
function parse_coo(entry, io::IO; header = (toks -> false))
    buf = Vector{UInt8}(undef, 1 << 24)
    carry = UInt8[]
    firstline = true
    toks = Int[]
    while !eof(io)
        nread = readbytes!(io, buf, length(buf))
        nread == 0 && break
        data = isempty(carry) ? view(buf, 1:nread) : vcat(carry, view(buf, 1:nread))
        last_nl = findlast(==(UInt8('\n')), data)
        if last_nl === nothing
            carry = collect(data); continue
        end
        p = 1
        while p <= last_nl
            q = p
            while data[q] != UInt8('\n'); q += 1; end
            # the line is data[p:q-1]
            if q > p && data[p] != UInt8('%') && data[p] != UInt8('#')
                # tokens
                empty!(toks); nz = false; nvals = 0; k = p
                while k < q
                    while k < q && (data[k] == UInt8(' ') || data[k] == UInt8('\t') || data[k] == UInt8('\r')); k += 1; end
                    k >= q && break
                    a = k
                    while k < q && !(data[k] == UInt8(' ') || data[k] == UInt8('\t') || data[k] == UInt8('\r')); k += 1; end
                    if length(toks) < 2
                        v = 0; neg = false
                        for r in a:k-1
                            c = data[r]
                            if c == UInt8('-'); neg = true
                            elseif UInt8('0') <= c <= UInt8('9'); v = 10v + (c - UInt8('0'))
                            end
                        end
                        push!(toks, neg ? -v : v)
                    else
                        nvals += 1
                        nz |= !iszero_token(data, a, k - 1)
                    end
                end
                if !isempty(toks)
                    if firstline
                        firstline = false
                        if header(toks, nvals, data, p, q - 1)
                            p = q + 1; continue
                        end
                    end
                    length(toks) == 2 && entry(toks[1], toks[2], nvals == 0 || nz)
                end
            end
            p = q + 1
        end
        carry = last_nl < length(data) ? collect(data[last_nl+1:end]) : UInt8[]
    end
    return nothing
end

"Open a possibly compressed file as a stream of its text."
function opentext(path)
    endswith(path, ".gz") && return open(`gzip -dc $path`)
    endswith(path, ".bz2") && return open(`bzip2 -dc $path`)
    return open(path)
end

"The pattern of a Matrix Market file: (n, I, J) with 1-based indices, explicit zeros dropped."
function read_mtx_pattern(path)
    io = opentext(path)
    banner = lowercase(readline(io))
    startswith(banner, "%%matrixmarket matrix coordinate") || error("$path: not a coordinate Matrix Market file")
    sym = !occursin("general", banner)
    n = 0; I = Int32[]; J = Int32[]
    parse_coo(io; header = (toks, nvals, d, a, b) -> begin
        # the size line: rows, columns, entries (the third is a "value" to the parser)
        n = toks[1]; toks[2] == n || error("$path: not square")
        nnz = parse(Int, strip(String(d[a:b])) |> s -> split(s)[3])
        sizehint!(I, nnz); sizehint!(J, nnz); true
    end) do i, j, nz
        nz && (push!(I, i); push!(J, j))
    end
    close(io)
    return n, I, J, sym
end

"""
The pattern of an M3E coordinate file. Its layout is not documented, so the reader accepts an
optional header line (the number of rows first) and 0- or 1-based indices, and checks the
number of rows against the collection's list.
"""
function read_coo_pattern(path, nrows)
    io = opentext(path)
    I = Int32[]; J = Int32[]
    parse_coo(io; header = (toks, nvals, d, a, b) -> toks[1] == nrows && (nvals == 0 || (nvals == 1 && toks[2] == nrows))) do i, j, nz
        nz && (push!(I, i); push!(J, j))
    end
    close(io)
    lo = min(minimum(I), minimum(J)); hi = max(maximum(I), maximum(J))
    if lo == 0
        I .+= Int32(1); J .+= Int32(1); hi += 1
    end
    hi == nrows || error("$path: indices reach $hi, but the matrix has $nrows rows")
    return nrows, I, J, false
end

# ------------------------------------------------------------- transversal and the graph

"""
Row permutation giving a zero-free diagonal: a maximum transversal by SuiteSparse BTF's
`btf_l_maxtrans` (the algorithm of MC21, as in [ADD96, §6.1]). `colptr` and `rowval` give the
pattern by columns, indexed from 1. Row `perm[k]` becomes row `k`; a structurally singular matrix
gets its unmatched rows in the unmatched columns, in order.
"""
function maxtrans(n, colptr, rowval)
    Ap = Vector{Int64}(colptr .- 1); Ai = Vector{Int64}(rowval .- 1)
    match = zeros(Int64, n); work = zeros(Int64, 5n); w = Ref(0.0)
    ccall((:btf_l_maxtrans, SuiteSparse_jll.libbtf), Int64,
        (Int64, Int64, Ptr{Int64}, Ptr{Int64}, Cdouble, Ptr{Cdouble}, Ptr{Int64}, Ptr{Int64}),
        n, n, Ap, Ai, 0.0, w, match, work)
    perm = zeros(Int, n); used = falses(n)
    for i in 1:n                      # row i is matched to column match[i] (from 0), or -1
        j = match[i] + 1
        if j >= 1
            perm[j] = i; used[i] = true
        end
    end
    free = [i for i in 1:n if !used[i]]; k = 1
    for j in 1:n
        if perm[j] == 0
            perm[j] = free[k]; k += 1
        end
    end
    return perm
end

"CSC pattern (colptr, rowval) of the entries (I, J), duplicates kept."
function csc(n, I, J)
    colptr = zeros(Int, n + 1)
    for j in J; colptr[j+1] += 1; end
    colptr[1] = 1
    for j in 1:n; colptr[j+1] += colptr[j]; end
    rowval = Vector{Int32}(undef, length(I)); next = copy(colptr)
    for k in eachindex(I)
        j = J[k]; rowval[next[j]] = I[k]; next[j] += 1
    end
    return colptr, rowval
end

"The pattern of A + A' without the diagonal, as 0-based CSR (xadj::Int64, adjncy::Int32)."
function symmetric_graph(n, I, J)
    deg = zeros(Int, n + 1)
    for k in eachindex(I)
        i, j = I[k], J[k]
        i == j && continue
        deg[i+1] += 1; deg[j+1] += 1
    end
    xadj = Vector{Int}(undef, n + 1); xadj[1] = 0
    for v in 1:n; xadj[v+1] = xadj[v] + deg[v+1]; end
    adj = Vector{Int32}(undef, xadj[end]); next = xadj[1:n] .+ 1
    for k in eachindex(I)
        i, j = I[k], J[k]
        i == j && continue
        adj[next[i]] = j - 1; next[i] += 1
        adj[next[j]] = i - 1; next[j] += 1
    end
    # sort each row and drop repeated entries
    out = 0; newx = Vector{Int}(undef, n + 1); newx[1] = 0
    for v in 1:n
        a, b = xadj[v] + 1, xadj[v+1]
        if a <= b
            seg = view(adj, a:b); sort!(seg)
            last = Int32(-1)
            for k in a:b
                if adj[k] != last
                    out += 1; adj[out] = adj[k]; last = adj[k]
                end
            end
        end
        newx[v+1] = out
    end
    resize!(adj, out)
    return newx, adj
end

function writebin(path, n, xadj, adj)
    tmp = path * ".tmp"
    open(tmp, "w") do io
        write(io, Int64(n), Int64(length(adj))); write(io, xadj); write(io, adj)
    end
    mv(tmp, path; force = true)
end

function readbin(path)
    open(path) do io
        n = read(io, Int64); len = read(io, Int64)
        xadj = Vector{Int64}(undef, n + 1); read!(io, xadj)
        adj = Vector{Int32}(undef, len); read!(io, adj)
        Bench.Graph(Int(n), Vector{Int}(xadj) .+ 1, Vector{Int}(adj) .+ 1)
    end
end

"Whether the possibly compressed file `path` holds a tar archive ('ustar' at byte 257)."
function istar(path)
    dec = endswith(path, ".bz2") ? `bzip2 -dc $path` : endswith(path, ".gz") ? `gzip -dc $path` : `cat $path`
    head = read(pipeline(ignorestatus(dec), `head -c 512`))
    return length(head) >= 262 && head[258:262] == b"ustar"
end

"Read a downloaded M3E file (coordinate text, gzip or bzip2, or a tar archive, compressed or not)."
function read_m3e(src, work, nrows)
    # some M3E files are tar archives whatever their names say: rtanis44m.coo.bz2 is one
    if endswith(src, ".tar.bz2") || istar(src)
        run(`tar -xf $src -C $work`); rm(src)
        files = [joinpath(r, f) for (r, _, fs) in walkdir(work) for f in fs]
        isempty(files) && error("$src is empty")
        big = files[argmax(filesize.(files))]
        println("  reading $(relpath(big, work)) (archive holds: ", join(relpath.(files, work), ", "), ")"); flush(stdout)
        ismtx = endswith(lowercase(big), ".mtx") || startswith(lowercase(open(readline, big)), "%%matrixmarket")
        n, I, J, sym = ismtx ? read_mtx_pattern(big) : read_coo_pattern(big, nrows)
    else
        n, I, J, sym = read_coo_pattern(src, nrows)
    end
    n == nrows || error("$src: $n rows, but the collection lists $nrows")
    return n, I, J, sym
end

"The downloaded file of a matrix of the larger set (the M3E file, or the SuiteSparse tar.gz)."
function rawpath(name)
    group, base = split(name, "/")
    joinpath(DATA, group, group == "M3E" ? M3E[base][1] : base * ".tar.gz")
end

"""
The binary graph of a matrix of the larger set. Downloads the matrix if needed, and, unless
`convert` is false (for downloading on a login node), converts it; the download is kept.
"""
function fetch_large(name; convert = true)
    bin = binpath(name)
    isfile(bin) && return bin
    group, base = split(name, "/")
    raw = rawpath(name); mkpath(dirname(raw))
    if !isfile(raw)
        if group == "M3E"
            url = "$M3E_URL/$(M3E[base][1])"
            println("downloading $url"); flush(stdout)
            Downloads.download(url, raw * ".part")
        else
            download_ssmc("$group/$base.tar.gz", raw * ".part")
        end
        mv(raw * ".part", raw)
    end
    convert || return raw
    work = mktempdir(dirname(raw))
    try
        println("converting $name"); flush(stdout)
        if group == "M3E"
            src = joinpath(work, basename(raw)); cp(raw, src)
            n, I, J, sym = read_m3e(src, work, M3E[base][2])
        else
            run(`tar -xzf $raw -C $work`)
            n, I, J, sym = read_mtx_pattern(joinpath(work, base, base * ".mtx"))
        end
        # as loadgraph does: a transversal when the pattern is unsymmetric with a zero diagonal
        if !sym
            colptr, rowval = csc(n, I, J)
            hasdiag = falses(n)
            for j in 1:n, p in colptr[j]:(colptr[j+1]-1)
                rowval[p] == j && (hasdiag[j] = true)
            end
            if !all(hasdiag) && !pattern_symmetric(n, colptr, rowval, I, J)
                perm = maxtrans(n, colptr, rowval)
                inv = invperm(perm)                       # A[perm, :]: row perm[k] becomes row k
                for k in eachindex(I); I[k] = inv[I[k]]; end
            end
            colptr = nothing; rowval = nothing
        end
        xadj, adj = symmetric_graph(n, I, J)
        I = nothing; J = nothing
        writebin(bin, n, xadj, adj)
        println("  $name: n = $n, edges = $(length(adj) ÷ 2)"); flush(stdout)
    finally
        rm(work; recursive = true, force = true)
    end
    return bin
end

"Is the pattern (by columns, from the entries I, J) symmetric?"
function pattern_symmetric(n, colptr, rowval, I, J)
    rc, rr = csc(n, J, I)                 # the transpose, by columns
    for j in 1:n
        a = sort(rowval[colptr[j]:colptr[j+1]-1]); b = sort(rr[rc[j]:rc[j+1]-1])
        unique!(a) == unique!(b) || return false
    end
    return true
end
