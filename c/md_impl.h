// md_impl.h -- the exact minimum degree algorithm, for one choice of integer
// types. md.c includes this file once for each choice, with these macros
// defined:
//
//   V       the integer type of the vertices, weights and degrees
//   E       the integer type of the positions in iw
//   I       the integer type of the tags in marker
//   V_MAX   the largest V
//   I_MAX   the largest I
//   MDF(f)  the name of the routine f for this choice
//
// The arrays are indexed from 1: entry 0 of each is not used. Only the input
// graph (xadj, adjncy) is indexed from 0.

// The list of a node or an element: `iw[pe:pe + len - 1]`, whose first
// `elen` entries are elements (for a node). The three are read together, so
// they are kept together.
typedef struct {
    E pe;
    V len;
    V elen;
} MDF(mdlist);

// The links of a node in a degree list (or a hash bucket), which are
// updated together.
typedef struct {
    V next;
    V prev;
} MDF(mdlink);

// The bounds of a node, which are read and written together: `degree`, the
// lower bound on its bd, and `extlen`, its upper bound (see `mdmain` for
// their other uses).
typedef struct {
    V degree;
    V extlen;
} MDF(mdbound);

static int MDF(md)(V n, V total, int64_t iwlen, const V *vwght, const V *xadj,
    const V *adjncy, int external, int exact, double dense, int mass, int twin, int compress,
    V *invp);
static V MDF(mdndense)(I *marker, V neqns, const V *xadj, const V *adjncy, double dense);
static void MDF(md_impl)(I *marker, V *superwght, MDF(mdbound) *bd, V *deghead, MDF(mdlink) *lk,
    V *wext, MDF(mdlist) *ls, V *iw, E iwlen,
    uint64_t *heads, V total, V neqns, int external, int exact, int mass, int twin,
    int compress, const V *vwght, const V *xadj, const V *adjncy, V ndense);
static V MDF(mdclasses)(V neqns, MDF(mdlist) *ls, const V *iw, const V *wext, MDF(mdbound) *bd,
    I *marker, V *deghead, MDF(mdlink) *lk, V *superwght);
static void MDF(mdmain)(I *marker, V *superwght, MDF(mdbound) *bd, V *deghead, MDF(mdlink) *lk,
    V *wext, MDF(mdlist) *ls, V *iw, E iwlen,
    uint64_t *heads, E pfree, V total, V neqns, int external, int exact, int mass,
    int twin, int merged, const V *vwght, V ndense);
static void MDF(mdelim)(V mdnode, MDF(mdlist) *ls, V *iw, E iwlen, E *pfreep,
    uint64_t *heads, V neqns, V *superwght, MDF(mdbound) *bd, V *deghead, MDF(mdlink) *lk,
    I *marker, V *wext, V *wflgp, V *lemaxp, V offset, int external,
    int twin, int mass, V fnum, V *rchszep, V *deltap, V *swghtp, V *fszep, V *fwghtp,
    V *mwghtp);
static void MDF(mdupdate)(V mdnode, V rchsze, V delta, V swght, V fwght, MDF(mdlist) *ls,
    V *iw, V *superwght, MDF(mdbound) *bd, V *deghead, MDF(mdlink) *lk, V *wext,
    I *marker, I *tagp, V neqns, V *mindegp, int external, int exact,
    V offset, V wleft, V mwght);
static void MDF(mdvisit)(V key, MDF(mdlist) *ls, V *iw, V *superwght, MDF(mdbound) *bd,
    V *deghead, MDF(mdlink) *lk, I *marker, I *tagp, V neqns,
    int external, V offset, V *mindegp);
static void MDF(mdrecompute)(V zhead, V elmnt, MDF(mdlist) *ls, V *iw, V *superwght,
    MDF(mdbound) *bd, V *deghead, MDF(mdlink) *lk, I *marker, I *tagp,
    V neqns, V *mindegp, int external, V offset);
static void MDF(mdremove)(V node, V *deghead, MDF(mdlink) *lk, V offset);
static V MDF(mdinsert)(V key, V mindeg, V node, int isexact, V *deghead, MDF(mdlink) *lk,
    V offset);
static V MDF(mdkey)(V deg, V wght, int external);
static V MDF(mdvwght)(const V *vwght, V node);
static E MDF(mdcompress)(V neqns, MDF(mdlist) *ls, V *iw, E pfree, uint64_t *heads);
static void MDF(mdnumber)(V neqns, MDF(mdlink) *lk, MDF(mdbound) *bd);

// This routine allocates the working arrays, with vertices, weights and
// degrees of type `V`, positions in `iw` of type `E`, and tags of type `I`,
// and computes the ordering. Unless the allocation fails, `invp[v]` is then
// the position of vertex `v`, both indexed from 0.
static int MDF(md)(V n, V total, int64_t iwlen, const V *vwght, const V *xadj,
        const V *adjncy, int external, int exact, double dense, int mass, int twin,
        int compress, V *invp) {
    int status = MD_OK;
    I *marker = (I *) md_malloc((size_t) n + 1, sizeof(I));
    V *superwght = (V *) md_malloc((size_t) n + 1, sizeof(V));
    MDF(mdbound) *bd = (MDF(mdbound) *) md_malloc((size_t) n + 1, sizeof(MDF(mdbound)));
    V *deghead = (V *) md_malloc(2 * ((size_t) total + 1) + 1, sizeof(V));
    MDF(mdlink) *lk = (MDF(mdlink) *) md_malloc((size_t) n + 1, sizeof(MDF(mdlink)));
    V *wext = (V *) md_malloc((size_t) n + 1, sizeof(V));
    MDF(mdlist) *ls = (MDF(mdlist) *) md_malloc((size_t) n + 1, sizeof(MDF(mdlist)));
    V *iw = (V *) md_malloc((size_t) iwlen + 1, sizeof(V));
    uint64_t *heads = (uint64_t *) md_malloc((size_t) ((iwlen + 63) / 64) + 1, sizeof(uint64_t));
    V *weights = NULL;

    if (marker == NULL || superwght == NULL || bd == NULL || deghead == NULL
            || lk == NULL || wext == NULL
            || ls == NULL || iw == NULL || heads == NULL) {
        status = MD_OUT_OF_MEMORY;
    }

    // the vertex weights, indexed from 1 (none if they are all 1)
    if (status == MD_OK && vwght != NULL) {
        weights = (V *) md_malloc((size_t) n + 1, sizeof(V));

        if (weights == NULL) {
            status = MD_OUT_OF_MEMORY;
        } else {
            for (V node = 1; node <= n; node++) {
                weights[node] = vwght[node - 1];
            }
        }
    }

    if (status == MD_OK) {
        // mark the dense nodes in `marker`
        V ndense = MDF(mdndense)(marker, n, xadj, adjncy, dense);

        MDF(md_impl)(marker, superwght, bd, deghead, lk,
            wext, ls, iw, (E) iwlen, heads, total, n, external, exact, mass,
            twin, compress, weights, xadj,
            adjncy, ndense);

        for (V node = 1; node <= n; node++) {
            invp[node - 1] = lk[node].next - 1;
        }
    }

    free(marker); free(superwght); free(bd); free(deghead); free(lk);
    free(wext); free(ls); free(iw); free(heads);
    free(weights);
    return status;
}

// This routine finds the dense nodes, as AMD does: the nodes with more than
// `max(16, dense * sqrt(neqns))` neighbors other than themselves (none if
// `dense` is negative). They are removed from the graph and numbered last.
// Returns their number, and, unless `dense` is negative, sets `marker[node]`
// to 1 for each dense node and 0 for the others.
static V MDF(mdndense)(I *marker, V neqns, const V *xadj, const V *adjncy, double dense) {
    V ndense = 0;

    if (!(dense < 0)) {
        double thresh = MD_MAX(16.0, dense * sqrt((double) neqns));

        for (V node = 1; node <= neqns; node++) {
            V istart = xadj[node - 1];
            V istop = xadj[node] - 1;
            V deg = istop - istart + 1; marker[node] = 0;

            // the self loops are not neighbors (only long lists are scanned)
            if ((double) deg > thresh) {
                for (V i = istart; i <= istop; i++) {
                    if (adjncy[i] + 1 == node) {
                        deg -= 1;
                    }
                }

                if ((double) deg > thresh) {
                    marker[node] = 1; ndense += 1;
                }
            }
        }
    }

    return ndense;
}

// This routine copies the adjacency structure into `iw`, and computes the
// ordering (`mdmain`).
static void MDF(md_impl)(
        I *marker,
        V *superwght,
        MDF(mdbound) *bd,
        V *deghead,
        MDF(mdlink) *lk,
        V *wext,
        MDF(mdlist) *ls,
        V *iw,
        E iwlen,
        uint64_t *heads,
        V total,
        V neqns,
        int external,
        int exact,
        int mass,
        int twin,
        int compress,
        const V *vwght,
        const V *xadj,
        const V *adjncy,
        V ndense) {

    // copy the adjacency structure into `iw`, dropping self loops (the graph
    // is indexed from 0), and keep the sum of the closed neighborhood of each
    // node in `wext`. With dense nodes (marked in `marker`, see `mdndense`),
    // they have no lists, the other lists leave them out, and `wext` is -1
    // for them
    E pfree = 1; V nmerge = 0;

    if (ndense == 0) {
        for (V node = 1; node <= neqns; node++) {
            ls[node].pe = pfree; V deg = 0; uint64_t hash = (uint64_t) node;
            E istart = (E) xadj[node - 1];
            E istop = (E) xadj[node] - 1;

            for (E i = istart; i <= istop; i++) {
                V neighbor = adjncy[i] + 1;

                if (neighbor != node) {
                    iw[pfree] = neighbor; pfree += 1;
                    deg += MDF(mdvwght)(vwght, neighbor);
                    hash += (uint64_t) neighbor;
                }
            }

            ls[node].len = (V) (pfree - ls[node].pe); bd[node].degree = deg;
            wext[node] = (V) (hash & (uint64_t) V_MAX);
        }
    } else {
        for (V node = 1; node <= neqns; node++) {
            ls[node].pe = pfree; V deg = 0; uint64_t hash = (uint64_t) node;

            if (marker[node] == 0) {
                E istart = (E) xadj[node - 1];
                E istop = (E) xadj[node] - 1;

                for (E i = istart; i <= istop; i++) {
                    V neighbor = adjncy[i] + 1;

                    if (neighbor != node && marker[neighbor] == 0) {
                        iw[pfree] = neighbor; pfree += 1;
                        deg += MDF(mdvwght)(vwght, neighbor);
                        hash += (uint64_t) neighbor;
                    }
                }
            }

            ls[node].len = (V) (pfree - ls[node].pe); bd[node].degree = deg;

            // dense nodes are not merged
            if (marker[node] == 0) {
                wext[node] = (V) (hash & (uint64_t) V_MAX);
            } else {
                wext[node] = -1;
            }
        }
    }

    // with `compress`, find the classes of nodes with the same closed
    // neighborhood: `extlen[node]` is the first node of the class of `node`,
    // or 0 if `node` is first. They are merged before the minimum degree
    // algorithm starts (`mdmain`)
    if (compress) {
        nmerge = MDF(mdclasses)(neqns, ls, iw, wext, bd, marker, deghead,
            lk, superwght);
    }

    // the lists of the first nodes of the classes keep only the first nodes
    // of the classes (the other nodes of a class adjacent to `node` are
    // adjacent to the first one, which `node`'s list holds too), and are
    // packed at the front of `iw` (the writes trail the reads)
    if (nmerge > 0) {
        E p = 1;

        for (V node = 1; node <= neqns; node++) {
            if (bd[node].extlen == 0) {
                E pstart = ls[node].pe; E pstop = pstart + (E) ls[node].len - 1;
                ls[node].pe = p;

                // branch-free: every entry is written, and the next one
                // overwrites it unless it is kept
                for (E q = pstart; q <= pstop; q++) {
                    V neighbor = iw[q];
                    iw[p] = neighbor; p += (E) (bd[neighbor].extlen == 0);
                }

                ls[node].len = (V) (p - ls[node].pe);
            }
        }

        pfree = p;
    }

    MDF(mdmain)(marker, superwght, bd, deghead, lk,
        wext, ls, iw, iwlen, heads, pfree, total, neqns, external, exact, mass, twin,
        nmerge > 0, vwght, ndense);
}

// This routine finds the classes of nodes with the same closed
// neighborhood. Such nodes are indistinguishable: with bd, merging them
// keeps the ordering exact. `wext[node]` holds the sum of the closed
// neighborhood of `node` (-1 for a dense node, which is not merged).
//
// First each node joins, unchecked, the first node with the same sum and
// length, found in a hash table of first nodes (buckets in `deghead`, chains
// in `lk[].prev`); the members of each first node are listed in order. Then
// each first node `r` with members marks its closed neighborhood with `r`,
// once, and each member is checked against the marks: it is in the class of
// `r` if it is marked and every other neighbor is marked (the lengths are
// equal). The members that fail
// are checked in turn against the first of them, and so on. Checking the
// members of a node together reads its marks while they are in cache. Sets
// `extlen[node]` to the first node of its class, or 0. Returns the number of
// nodes merged.
//
// input parameters:
//
//   - `neqns`: number of equations
//   - `(ls, iw)`: the adjacency structure
//   - `wext`: the sums of the closed neighborhoods
//
// output parameters:
//
//   - `extlen`: the first node of the class of each node, or 0
//
// working arrays:
//
//   - `marker`: marks of the closed neighborhoods
//   - `deghead`: buckets of the hash table
//   - `lk[].prev`: chains of the hash table
//   - `(ls[].elen, superwght, lk[].next)`: the list of members of each first
//     node
//     (its first and last member, and the next member of each member)
static V MDF(mdclasses)(
        V neqns,
        MDF(mdlist) *ls,
        const V *iw,
        const V *wext,
        MDF(mdbound) *bd,
        I *marker,
        V *deghead,
        MDF(mdlink) *lk,
        V *superwght) {
    V nmerge = 0;

    // buckets: a power of two between `neqns` and `2 neqns`
    int64_t nb = 1;

    while (nb < (int64_t) neqns) {
        nb <<= 1;
    }

    uint64_t bmask = (uint64_t) (nb - 1);

    for (int64_t b = 1; b <= nb; b++) {
        deghead[b] = 0;
    }

    for (V node = 1; node <= neqns; node++) {
        marker[node] = 0;
    }

    // each node joins the first node with the same sum and length, unchecked
    for (V node = 1; node <= neqns; node++) {
        V h = wext[node]; bd[node].extlen = 0; ls[node].elen = 0;

        if (!(h < 0)) {
            V nlen = ls[node].len; int64_t b = (int64_t) (md_mix((uint64_t) h) & bmask) + 1;
            V r = deghead[b];

            while (r > 0 && !(wext[r] == h && ls[r].len == nlen)) {
                r = lk[r].prev;
            }

            if (r > 0) {
                bd[node].extlen = r; lk[node].next = 0;

                if (ls[r].elen == 0) {
                    ls[r].elen = node;
                } else {
                    lk[superwght[r]].next = node;
                }

                superwght[r] = node;
            } else {
                lk[node].prev = deghead[b]; deghead[b] = node;
            }
        }
    }

    // check the members of each first node against its marks
    for (V node = 1; node <= neqns; node++) {
        if (bd[node].extlen == 0 && ls[node].elen > 0) {
            V head = node; V member = ls[node].elen;

            while (member > 0) {
                // mark the closed neighborhood of `head`
                I tag = (I) head; marker[head] = tag;
                E rstart = ls[head].pe; E rstop = rstart + (E) ls[head].len - 1;

                for (E q = rstart; q <= rstop; q++) {
                    marker[iw[q]] = tag;
                }

                // the members that fail are listed, in order, for the next
                // round
                V fhead = 0; V ftail = 0;

                while (member > 0) {
                    V next = lk[member].next;
                    E pstart = ls[member].pe; E pstop = pstart + (E) ls[member].len - 1;
                    int same = marker[member] == tag;

                    if (same) {
                        for (E q = pstart; q <= pstop; q++) {
                            V u = iw[q];

                            if (u != head && marker[u] != tag) {
                                same = 0;
                                break;
                            }
                        }
                    }

                    if (same) {
                        bd[member].extlen = head; nmerge += 1;
                    } else {
                        lk[member].next = 0;

                        if (ftail == 0) {
                            fhead = member;
                        } else {
                            lk[ftail].next = member;
                        }

                        ftail = member;
                    }

                    member = next;
                }

                // the first member that failed is the first node of a new
                // class, which the others are checked against
                head = fhead; member = 0;

                if (head > 0) {
                    bd[head].extlen = 0; member = lk[head].next;
                }
            }
        }
    }

    return nmerge;
}

// This routine implements the exact minimum degree algorithm. It makes use
// of the implicit representation of elimination graphs by quotient graphs,
// and the notion of indistinguishable nodes. It also implements the
// modification by minimum external degree.
//
// The degree of a node is kept as a lower bound, which is exact for some
// nodes. Let the key of a node be its bound plus 1 (with external bd)
// or plus its weight (with bd). The algorithm repeats the following.
// If an exact node has the minimum key, it is eliminated (`mdelim`,
// `mdupdate`), and the nodes of its reachable set get new bounds.
// Otherwise the nodes at the minimum key with the most recent element of the
// first node of their list (a group) are recomputed at once (`mdrecompute`,
// from `mdvisit`), and the search starts over.
//
// A node of weight w stands for w indistinguishable nodes, so the degree of
// a node is the weight of its closed neighborhood minus one, and its external
// degree is the weight of its neighbors outside its supernode.
//
// input parameters:
//
//   - `neqns`: number of equations
//   - `total`: sum of the vertex weights
//   - `vwght`: vertex weights (none if they are all 1)
//   - `external`: minimize the external degree instead of the degree. Nodes
//     are indistinguishable if they lie in the reachable set of a pivot and
//     have the same elements and neighbors there; elements contained in a
//     reachable set are absorbed into the new element (aggressive
//     absorption). The ordering is exact for these supernodes.
//   - `exact`: exact degrees. Otherwise the bounds are the approximate
//     degrees of AMD (Amestoy, Davis and Duff), upper bounds, which are
//     taken as exact and never recomputed (as in AMD with external bd,
//     and its variant AMDATR with bd). They are a little tighter than
//     AMD's: its second bound, the old bound plus the new element, here
//     also loses the pivot (see `mdelim`), so the ordering may differ from
//     AMD's even apart from ties.
//   - `mass`: mass elimination. Each node of the reachable set whose only
//     neighbors are those of the new element (it lies in no other element,
//     and has no other neighbors) is eliminated with the pivot.
//   - `twin`: false-twin elimination. Each node outside the reachable set
//     whose neighbors are exactly the reachable set of the pivot, which has
//     never been in a reachable set, and whose weight (with bd) is that
//     of the pivot, is eliminated right after the pivot's supernode (see
//     `mdelim`).
//   - `merged`: merge the classes in `extlen` first. On input, `extlen[node]`
//     is the first node of the class of `node` (nodes with the same closed
//     neighborhood), or 0 if `node` is first (see `mdclasses`)
//   - `iwlen`: length of `iw`
//   - `ndense`: the number of dense nodes (see `mdndense`). They are left
//     out of the graph (`wext` is -1 for them on input, and their lists are
//     empty), and numbered last, in order: the ordering is exact for the
//     graph without them.
//
// updated parameters:
//
//   - `(ls, iw)`: quotient graph. On input, it holds the adjacency
//     structure (with `merged`, the lists of the first nodes of the classes,
//     which hold only first nodes), and `degree` the weight of the neighbors
//     of each node. For an uneliminated node, the list
//     `iw[ls[node].pe:ls[node].pe + ls[node].len - 1]` holds `ls[node].elen`
//     elements, sorted by elimination order, followed by its uneliminated
//     neighbors;
//     for an eliminated node (element), it holds the nodes in the element.
//     An element is absorbed, and the list of a merged node released, by
//     setting its length to 0. Destroyed on output.
//   - `pfree`: the quotient graph is stored in `iw[1:pfree - 1]`
//
// output parameters:
//
//   - `lk[node].next`: the minimum degree ordering (repurposed from the
//     degree list links)
//
// working arrays:
//
//   - `deghead`: `deghead[key]` points to the first exact node with a key,
//     and `deghead[key + total + 1]` to the first node that is not exact, or
//     0 if there are no such nodes
//   - `lk`: the links of the degree lists, `next` and `prev`. `next`, during
//     the algorithm, points to the next node in the degree list
//     (or hash bucket) associated with node, or stores negative values for
//     eliminated/merged nodes (`-(neqns + rank)` for an eliminated principal
//     node, the `rank`-th supernode eliminated, and -parent for a merged
//     node). During a visit, the next node in a group. After algorithm,
//     stores the final ordering.
//     `prev` points to the previous node in a degree list associated with
//     node, or the negative of the index in `deghead` of its list (if node
//     was the first in it), or 0 if the node is not in the degree lists.
//     While indistinguishable nodes are detected, the hash bucket of node.
//     During a visit, the first node of the group of an element.
//   - `bd[].degree` (`degree` below, and `extlen` for `bd[].extlen`): the
//     bound on the external degree of each uneliminated
//     supernode; for an element, the weight of the nodes in it
//   - `superwght`: the weight of the supernodes. It is positive exactly for
//     the uneliminated supernodes outside the reachable set being formed: it
//     is negated for the nodes of that set and for the pivot, and 0 for
//     merged nodes and the nodes eliminated with a pivot. For an element it
//     is the flag of the element, negated (so every scan that keeps the
//     positive entries of a list drops the elements): 0 if it is absorbed;
//     otherwise more than `-wflg` if it has not been met at the current
//     elimination, and `-wflg` minus the weight of its nodes outside the
//     reachable set if it has. Nodes and elements share the indices, so the
//     scans of the lists read one array, holding only live entries.
//   - `wext`: for a node of the reachable set, the first term of its bound
//     (see `mdelim`).
//   - hash buckets, used to detect indistinguishable nodes, share `deghead`
//     with the degree lists. They use its last entries, whose lists (not
//     exact, with keys near `total`) are almost always empty: the first node
//     of the bucket at `deghead[b]` is `-deghead[b]` if no degree list starts
//     there, and otherwise `lk[deghead[b]].prev`, which is restored to `-b`
//     once the bucket is processed. The hash of a node of the reachable set
//     is kept in `marker` (see `mdelim`).
//   - `extlen`: for an element, the number of its nodes outside the element
//     being recomputed, which come first in its list (see `mdrecompute`).
//     For an uneliminated node, an upper bound on its degree (for a node of
//     the reachable set, the second term of its new bound, and then its new
//     upper bound: see `mdelim` and `mdupdate`).
//   - `marker`: temporary marker vector, used with increasing tags. A node
//     of the reachable set holds its hash there, as a negative number, until
//     the indistinguishable nodes are merged
//   - `heads`: the first entries of the lists, while `iw` is compressed (see
//     `mdcompress`)
static void MDF(mdmain)(
        I *marker,
        V *superwght,
        MDF(mdbound) *bd,
        V *deghead,
        MDF(mdlink) *lk,
        V *wext,
        MDF(mdlist) *ls,
        V *iw,
        E iwlen,
        uint64_t *heads,
        E pfree,
        V total,
        V neqns,
        int external,
        int exact,
        int mass,
        int twin,
        int merged,
        const V *vwght,
        V ndense) {
    // initialization for the minimum degree algorithm. A dense node has weight
    // 0, so it stays out of the degree lists, and `wdense` is their weight
    V wdense = 0;

    for (V node = 1; node <= neqns; node++) {
        marker[node] = 0;
        superwght[node] = MDF(mdvwght)(vwght, node);
        ls[node].elen = 0;
        lk[node].next = 0;
        lk[node].prev = 0;

        if (ndense > 0 && wext[node] < 0) {
            wdense += superwght[node]; superwght[node] = 0;
        }
    }

    for (V key = 1; key <= 2 * (total + 1); key++) {
        deghead[key] = 0;
    }

    // merge the classes of nodes with the same closed neighborhood
    // (`extlen`): each node joins the first node of its class. The degree of
    // the first node counted the other nodes of its class, which are not
    // external to the supernode
    if (merged) {
        for (V node = 1; node <= neqns; node++) {
            V r = bd[node].extlen;

            if (r > 0) {
                superwght[r] += superwght[node]; superwght[node] = 0;
                lk[node].next = -r; ls[node].len = 0;
            }
        }

        for (V node = 1; node <= neqns; node++) {
            if (bd[node].extlen == 0) {
                bd[node].degree -= superwght[node] - MDF(mdvwght)(vwght, node);
            }

            bd[node].extlen = 0;
        }
    }

    // - `mindeg` is the current minimum key
    // - `rank` counts the eliminated supernodes plus 1, and `wleft` is the
    //   weight of the uneliminated nodes (but for the dense nodes)
    // - `tag` is used to facilitate marking nodes; the tags are reset
    //   before they overflow
    // - `wflg` is the flag of `wext`, and `lemax` the largest weight of an
    //   element
    // - `offset` separates the keys of the lists that are not exact
    V mindeg = total + 1; V rank = 1; V wleft = total - wdense; I tag = 0;
    V wflg = 1; V lemax = 0; V offset = total + 1;

    // `degree` holds the weight of the neighbors of each node outside its
    // supernode (summed while the adjacency was copied)
    for (V node = 1; node <= neqns; node++) {
        // dense nodes and merged nodes stay out of the degree lists
        if (superwght[node] > 0) {
            V deg = bd[node].degree; bd[node].extlen = deg;
            V key = MDF(mdkey)(deg, superwght[node], external);

            if (key > 1) {
                mindeg = MDF(mdinsert)(key, mindeg, node, 1, deghead, lk, offset);
            } else {
                // eliminate node of degree 0
                lk[node].next = -(neqns + rank); rank += 1; wleft -= superwght[node];
            }
        }
    }

    // each step uses fewer than `8 neqns + 64` tags: reset them before they
    // overflow
    I tagmax = I_MAX - (I) 8 * (I) neqns - (I) 64;

    while (wleft > 0) {
        // find the pivot `mdnode`. If no node at the minimum key is exact,
        // one group of them is recomputed, and the search starts over
        V mdnode = 0;

        while (mdnode == 0) {
            if (tag > tagmax) {
                for (V node = 1; node <= neqns; node++) {
                    marker[node] = 0;
                }

                tag = 0;
            }

            while (mindeg <= total && !(deghead[mindeg] > 0) && !(deghead[mindeg + offset] > 0)) {
                mindeg += 1;
            }

            if (deghead[mindeg] > 0) {
                // remove `mdnode` from the degree structure. The exact nodes
                // at the minimum key go before the others are recomputed:
                // their eliminations may touch those nodes and give them new
                // bounds
                mdnode = deghead[mindeg];
                MDF(mdremove)(mdnode, deghead, lk, offset);

                // the new head of the list is likely the next pivot: ask for
                // its fields and its list while `mdnode` is eliminated
                V nxnode = deghead[mindeg];

                if (nxnode > 0) {
                    md_prefetch(superwght, nxnode);
                    md_prefetch(bd, nxnode); md_prefetch(ls, nxnode);
                    md_prefetch(iw, ls[nxnode].pe);
                }
            } else {
                // recompute every node at the minimum key
                MDF(mdvisit)(mindeg, ls, iw, superwght,
                    bd, deghead, lk, marker,
                    &tag, neqns, external, offset, &mindeg);
            }
        }

        lk[mdnode].prev = 0;
        lk[mdnode].next = -(neqns + rank);

        // `mdnode` is the last supernode
        if (superwght[mdnode] >= wleft) {
            rank += 1;
            break;
        }

        // eliminate `mdnode` and perform quotient graph
        // transformation. The nodes of the reachable set left with only the
        // new element are eliminated with `mdnode` (mass elimination). Mass
        // elimination is skipped when `mdnode` has false twins: a node of the
        // reachable set adjacent only to the new element and to them is not
        // indistinguishable from `mdnode`, and it must follow them (they are
        // numbered right after the supernode of `mdnode`)
        V rchsze, delta, swght, fsze, fwght, mwght;
        MDF(mdelim)(mdnode,
            ls, iw, iwlen, &pfree, heads, neqns, superwght, bd,
            deghead, lk, marker, wext, &wflg, &lemax,
            offset, external, twin, mass, rank + 1, &rchsze, &delta, &swght, &fsze, &fwght,
            &mwght);

        // merge the indistinguishable nodes of the reachable set, assign
        // their bounds, and return them to the degree structure. The
        // reachable set also loses the false twins of `mdnode`
        MDF(mdupdate)(mdnode, rchsze, delta, swght, fwght, ls,
            iw, superwght, bd, deghead, lk,
            wext, marker, &tag,
            neqns, &mindeg, external, exact,
            offset, wleft, mwght);

        rank += 1 + fsze; wleft -= swght + fwght + mwght;
    }

    // the dense nodes, the only nodes not yet numbered, are numbered last, in
    // order
    if (ndense > 0) {
        for (V node = 1; node <= neqns; node++) {
            if (lk[node].next == 0) {
                lk[node].next = -(neqns + rank); rank += 1;
            }
        }
    }

    MDF(mdnumber)(neqns, lk, bd);
}

// This routine eliminates the node `mdnode` of minimum degree from the
// adjacency structure, which is stored in the quotient graph format. It
// forms the reachable set of `mdnode`, absorbs the elements adjacent to
// `mdnode`, and computes, for every other element adjacent to the reachable
// set, the weight of its nodes outside the reachable set. The elements with
// none are absorbed (aggressive absorption). The lists of the nodes in the
// reachable set are purged (with `mass`, a node left with only the new
// element is eliminated with `mdnode`), and the terms of their bounds are
// gathered:
// `wext[u]` is the weight of their uneliminated neighbors plus their largest
// external part, and `extlen[u]` the sum of their other external parts, or
// less: the upper bound `wext[u] + extlen[u]` is also at most the old one,
// `extlen[u]` on input, less `mdnode` and its false twins. This is AMD's
// second bound, tightened: AMD does not subtract `mdnode`, though it is a
// neighbor that the node loses. The nodes are placed in hash buckets, and
// the reachable set becomes the new element `mdnode`.
//
// With `twin`, the false twins of `mdnode` are found first: the nodes
// outside the reachable set whose neighbors are exactly the reachable set.
// Each lies in every list of the reachable set, so only the shortest is
// scanned. A node of it qualifies if it has never been in a reachable set
// (its adjacency is then all in its list, and its degree is exact), its
// degree (and, with bd, its weight) is that of `mdnode`, and its list
// holds no node outside the reachable set. Once
// `mdnode` is eliminated, it is simplicial and has the key of `mdnode`. It
// leaves the quotient graph, numbered right after the supernode of
// `mdnode`: its weight is set to 0 before the lists are purged, so it drops
// out of them.
//
// The reachable set is written to `iw` as it is formed, and becomes the list of
// the new element. If `mdnode` is adjacent to no element, its list of
// uneliminated neighbors holds the reachable set, which is formed there, in
// place. Otherwise it is formed at `pfree`, after a compression if the tail of
// `iw` is too short: it holds fewer than `neqns` nodes, and at most
// `degree[mdnode]` (each node weighs at least 1). That fits after a
// compression: the lists take at most `nnz` entries, and `iw` has at least
// `nnz + 2 neqns` (see `md`).
//
// input parameters:
//
//   - `mdnode`: node of minimum degree
//   - `neqns`: number of equations
//   - `iwlen`: length of `iw`
//   - `offset`: separates the keys of the lists that are not exact
//   - `external`: the keys are external degrees (the false twins need not
//     have the weight of `mdnode`)
//   - `twin`: find the false twins of `mdnode`
//   - `mass`: mass elimination
//   - `fnum`: the rank of the first false twin (the rank after that of
//     `mdnode`)
//
// updated parameters:
//
//   - `(ls, iw)`: quotient graph
//   - `pfree`: the quotient graph is stored in `iw[1:pfree - 1]`
//   - `heads`: working array of `mdcompress`
//   - `superwght`: weight of the supernodes; on output, negative for
//     `mdnode`
//   - `degree`: on output, `degree[mdnode]` is the weight of the nodes in the
//     new element
//   - `(deghead, lk)`: degree lists; on output, the
//     nodes in the reachable set are removed from them, and the false twins
//     are numbered in `lk[node].next`
//   - `marker`: on output, the nodes in the reachable set are placed in hash
//     buckets, which share `deghead` with the degree lists (`lk` holds
//     their buckets and links), and each holds its hash in
//     `marker`, as a negative number, so that it is never taken for a tag
//   - `(superwght, wflg, lemax)`: external parts of the elements (negated,
//     in `superwght`)
//
// output parameters:
//
//   - `rchsze`: size of the reachable set, which is the list of the new
//     element `mdnode`
//   - `(wext, extlen)`: for each node of the reachable set, the terms of its
//     bound
//   - `delta`: the weight of the reachable set, but for the nodes
//     eliminated with `mdnode`
//   - `swght`: the weight of `mdnode`
//   - `fsze`: the number of false twins of `mdnode` (supernodes)
//   - `fwght`: their weight
//   - `mwght`: the weight of the nodes eliminated with `mdnode` (mass
//     elimination: the nodes of the reachable set whose purged list holds
//     only the new element; none if `mdnode` has false twins). They leave
//     the quotient graph: their weight is 0, and `lk[node].next` is `-mdnode`
static void MDF(mdelim)(
        V mdnode,
        MDF(mdlist) *ls,
        V *iw,
        E iwlen,
        E *pfreep,
        uint64_t *heads,
        V neqns,
        V *superwght,
        MDF(mdbound) *bd,
        V *deghead,
        MDF(mdlink) *lk,
        I *marker,
        V *wext,
        V *wflgp,
        V *lemaxp,
        V offset,
        int external,
        int twin,
        int mass,
        V fnum,
        V *rchszep,
        V *deltap,
        V *swghtp,
        V *fszep,
        V *fwghtp,
        V *mwghtp) {
    E pfree = *pfreep; V wflg = *wflgp; V lemax = *lemaxp;

    // the pivot leaves the quotient graph
    V swght = superwght[mdnode]; superwght[mdnode] = -swght;

    // the reachable set is written to `iw[rstart:rstop]` as it is formed:
    // in place if `mdnode` is adjacent to no element, and otherwise at the
    // end of `iw` (compress it first if the tail is too short)
    int inplace = ls[mdnode].elen == 0;
    E rstart;

    if (inplace) {
        rstart = ls[mdnode].pe;
    } else {
        E need = (E) MD_MIN(bd[mdnode].degree, neqns);

        if (pfree + need - 1 > iwlen) {
            pfree = MDF(mdcompress)(neqns, ls, iw, pfree, heads);
            assert(pfree + need - 1 <= iwlen);
        }

        rstart = pfree;
    }

    // - `iw[estart:estop]` is the list of elements adjacent to `mdnode`
    // - `iw[nstart:nstop]` is the list of its uneliminated neighbors
    E estart = ls[mdnode].pe;
    E estop = estart + (E) ls[mdnode].elen - 1;
    E nstart = estop + 1;
    E nstop = estart + (E) ls[mdnode].len - 1;

    // form the reachable set: the weight of its nodes is negated, and they
    // are removed from the degree structure. With `twin`, `rsum` is the
    // weight of the set, and `rbest` its node with the fewest neighbors in
    // its list (`lbest`)
    V rchsze = 0; V rsum = 0; V rbest = 0; V lbest = V_MAX;

    for (E i = estart; i <= estop; i++) {
        V elmnt = iw[i];

        // ask for the length and the list of the next element
        V nxelmnt = iw[MD_MIN(i + 1, estop)];
        md_prefetch(ls, nxelmnt); md_prefetch(iw, ls[nxelmnt].pe);

        E jstart = ls[elmnt].pe;
        E jstop = jstart + (E) ls[elmnt].len - 1;

        for (E j = jstart; j <= jstop; j++) {
            V node = iw[j]; V wght = superwght[node];

            if (wght > 0) {
                superwght[node] = -wght;
                iw[rstart + (E) rchsze] = node; rchsze += 1;
                MDF(mdremove)(node, deghead, lk, offset);

                // the fields and the list of `node` are read only after
                // the reachable set is formed: ask for them now
                md_prefetch(ls, node);
                md_prefetch(bd, node); md_prefetch(iw, ls[node].pe);

                if (twin) {
                    rsum += wght; V nlen = ls[node].len - ls[node].elen;

                    if (nlen < lbest) {
                        lbest = nlen; rbest = node;
                    }
                }
            }
        }

        // element absorption: `elmnt` is absorbed into the new element
        ls[elmnt].len = 0; superwght[elmnt] = 0;
    }

    for (E i = nstart; i <= nstop; i++) {
        V node = iw[i]; V wght = superwght[node];

        if (wght > 0) {
            // (in place, the write trails the read)
            superwght[node] = -wght;
            iw[rstart + (E) rchsze] = node; rchsze += 1;
            MDF(mdremove)(node, deghead, lk, offset);
            md_prefetch(ls, node);
            md_prefetch(bd, node); md_prefetch(iw, ls[node].pe);

            if (twin) {
                rsum += wght; V nlen = ls[node].len - ls[node].elen;

                if (nlen < lbest) {
                    lbest = nlen; rbest = node;
                }
            }
        }
    }

    // false twins of `mdnode`: they lie in the list of `rbest`. Each is
    // numbered (from `fnum`), leaves the degree lists, and gets weight 0 so
    // that the purge below drops it
    V fsze = 0; V fwght = 0;

    if (twin && lbest < V_MAX) {
        V tdeg = rsum;
        E pstart = ls[rbest].pe + (E) ls[rbest].elen;
        E pstop = ls[rbest].pe + (E) ls[rbest].len - 1;

        for (E p = pstart; p <= pstop; p++) {
            V node = iw[p]; V wght = superwght[node];

            // cheapest tests first: the weight is in hand
            if (wght > 0 && (external || wght == swght) &&
                    bd[node].degree == tdeg && ls[node].elen == 0) {
                // every neighbor of `node` must lie in the reachable set
                int same = 1;
                E qstart = ls[node].pe;
                E qstop = qstart + (E) ls[node].len - 1;

                for (E q = qstart; q <= qstop; q++) {

                    if (superwght[iw[q]] > 0) {
                        same = 0;
                        break;
                    }
                }

                if (same) {
                    MDF(mdremove)(node, deghead, lk, offset);
                    lk[node].next = -(neqns + fnum + fsze); fsze += 1;
                    superwght[node] = 0; ls[node].len = 0; fwght += wght;
                }
            }
        }
    }

    // the list of `mdnode` is released (its elements were absorbed above):
    // the reachable set takes its place
    E rstop = rstart + (E) rchsze - 1;
    ls[mdnode].len = 0; ls[mdnode].elen = 0;

    // advance the flag of the elements by more than the weight of any element
    // (reset it before it overflows)
    if ((int64_t) wflg + 2 * ((int64_t) lemax + 1) >= (int64_t) V_MAX) {
        for (V node = 1; node <= neqns; node++) {
            if (superwght[node] < 0 && lk[node].next < -neqns) {
                superwght[node] = -1;
            }
        }

        wflg = 1;
    }

    wflg += lemax + 1;

    // for each element adjacent to a node in the reachable set, compute
    // `-superwght[elmnt] - wflg`, the weight of the nodes of `elmnt` outside
    // the reachable set

    for (E r = rstart; r <= rstop; r++) {
        V rnode = iw[r]; V rwght = -superwght[rnode];
        E jstart = ls[rnode].pe;
        E jstop = jstart + (E) ls[rnode].elen - 1;

        for (E j = jstart; j <= jstop; j++) {
            V elmnt = iw[j]; V we = -superwght[elmnt];

            if (we != 0) {
                if (we < wflg) {
                    we = wflg + bd[elmnt].degree;
                }

                superwght[elmnt] = -(we - rwght);
            }
        }
    }

    // for each node in the reachable set, do the following... The hash
    // buckets are many (32 to 64 per node), so that a node is seldom in a
    // bucket with another
    // the weight of the nodes eliminated with `mdnode` (mass elimination,
    // skipped when it has false twins: a node of the reachable set adjacent
    // only to the new element and to them is not indistinguishable from
    // `mdnode`, and it must follow them)
    V mwght = 0; mass = mass && fsze == 0;
    int64_t hashmask = MD_MIN(md_nextpow2(MD_MAX(32 * (int64_t) rchsze, (int64_t) 1)), md_prevpow2(2 * ((int64_t) offset))) - 1;

    for (E r = rstart; r <= rstop; r++) {
        V rnode = iw[r];

        // purge inactive quotient neighbors of `rnode`: absorbed elements,
        // and eliminated nodes, merged nodes, and nodes in the reachable set
        // (they are now reachable through the new element). The elements of
        // `rnode` are `iw[p1:p2]` and its neighbors are `iw[p3:p4]`; `pn` is
        // the next free position, and `pv` the position of the first
        // neighbor after the purging. Along the way, `elmax` is the largest
        // external part, `elsum` their sum, `nwght` the weight of the
        // neighbors, and `hash` the sum of the entries kept.
        E p1 = ls[rnode].pe;
        E p2 = p1 + (E) ls[rnode].elen - 1;
        E p3 = p2 + 1;
        E p4 = p1 + (E) ls[rnode].len - 1;
        E pn = p1; uint64_t hash = 0;
        V elmax = 0; V elsum = 0; V nwght = 0;

        for (E p = p1; p <= p2; p++) {
            V elmnt = iw[p]; V we = -superwght[elmnt];

            if (we != 0) {
                V dext = we - wflg;

                if (dext == 0) {
                    // aggressive absorption: `elmnt` lies in the reachable set
                    ls[elmnt].len = 0; superwght[elmnt] = 0;
                } else {
                    iw[pn] = elmnt; pn += 1; hash += (uint64_t) elmnt;
                    elmax = MD_MAX(elmax, dext); elsum += dext;
                }
            }
        }

        E pv = pn;

        for (E p = p3; p <= p4; p++) {
            V node = iw[p]; V wght = superwght[node];

            if (wght > 0) {
                iw[pn] = node; pn += 1; hash += (uint64_t) node;
                nwght += wght;
            }
        }

        if (mass && pn == p1) {
            // mass elimination: only the new element is left, so `rnode` is
            // eliminated with `mdnode` (with bd, it is indistinguishable
            // from it). It leaves the reachable set, and gets no hash bucket
            mwght -= superwght[rnode]; superwght[rnode] = 0;
            lk[rnode].prev = 0; lk[rnode].next = -mdnode;
            ls[rnode].len = ls[rnode].elen = 0;
        } else {
            // the upper bound, less the weight of the reachable set: the
            // neighbors and every external part, or the old bound less `mdnode`
            // and its false twins
            V hi = MD_MIN(nwght + elsum, bd[rnode].extlen - swght - fwght);
            wext[rnode] = nwght + elmax; bd[rnode].extlen = hi - wext[rnode];

            // append the new element `mdnode` to the element list, which stays
            // sorted by elimination order: move the first neighbor to the end
            // (`rnode` lost at least one entry, so there is room)
            iw[pn] = iw[pv]; iw[pv] = mdnode;
            ls[rnode].elen = (V) (pv - p1) + 1;
            ls[rnode].len = (V) (pn - p1) + 1;

            // and place `rnode` in a hash bucket, by the mixed sum of its list, to
            // detect indistinguishable nodes
            hash = md_mix(hash);
            marker[rnode] = -(I) (hash & (uint64_t) I_MAX) - 1;
            V bucket = 2 * offset - (V) ((hash >> 32) & (uint64_t) hashmask);
            lk[rnode].prev = bucket;
            V head = deghead[bucket];

            if (head > 0) {
                // a degree list starts at `deghead[bucket]`: its first node
                // holds the bucket
                V bnode = lk[head].prev;

                if (bnode > 0) {
                    lk[rnode].next = bnode;
                } else {
                    lk[rnode].next = 0;
                }

                lk[head].prev = rnode;
            } else {
                lk[rnode].next = -head;
                deghead[bucket] = -rnode;
            }
        }
    }

    // the reachable set is the list of the new element `mdnode`: make its
    // nodes active again
    V ewght = 0;

    for (E r = rstart; r <= rstop; r++) {
        V rnode = iw[r]; V rwght = -superwght[rnode]; superwght[rnode] = rwght;
        ewght += rwght;
    }

    if (!inplace) {
        pfree = rstop + 1;
    }

    ls[mdnode].pe = rstart; ls[mdnode].len = rchsze;
    bd[mdnode].degree = ewght; superwght[mdnode] = -1;
    *rchszep = rchsze; *pfreep = pfree; *deltap = ewght; *swghtp = swght; *wflgp = wflg; *lemaxp = MD_MAX(lemax, ewght); *fszep = fsze; *fwghtp = fwght; *mwghtp = mwght;
}

// This routine updates the degree structure after the elimination of
// `mdnode`. Indistinguishable nodes in the reachable set are detected by
// hashing their quotient neighbors, and merged into supernodes. Let `m` be
// the weight of the nodes eliminated with `mdnode` (mass elimination, in
// `mdelim`). Each supernode of the reachable set gets the bound
//
//     delta - w(u) + wext[u],
//
// raised to its old bound minus `swght + fwght + m` (and minus the weight of
// the nodes merged into it). It is exact if it equals the upper bound, the same expression
// with `extlen[u]` added, at most the weight of the nodes left (AMD's
// approximate bd, but for the pivot: see `mdelim`). Without `exact`,
// every supernode gets the upper bound instead, and is taken as exact. With
// external bd, the supernodes whose bound is less than
// `max(0, delta - swght) + w(u) - 1` are recomputed at once (`mdrecompute`).
// The supernodes are returned to the degree lists.
//
// input parameters:
//
//   - `mdnode`: the eliminated node
//   - `rchsze`: the size of the reachable set of `mdnode`, which is its list
//   - `delta`: the weight of the reachable set, but for the nodes
//     eliminated with `mdnode`
//   - `swght`: the weight of `mdnode`
//   - `fwght`: the weight of the false twins of `mdnode` (see `mdelim`)
//   - `mwght`: the weight of the nodes eliminated with `mdnode`
//   - `(ls, iw)`: quotient graph
//   - `(wext, extlen)`: the terms of the bounds (see `mdelim`); on output,
//     `extlen[u]` is the upper bound of each node `u` of the reachable set
//   - `external`: key the degree lists by external degree instead of degree
//   - `exact`: exact degrees (otherwise approximate)
//   - `offset`: separates the keys of the lists that are not exact
//   - `wleft`: the weight of the uneliminated nodes (but for the dense
//     nodes), with `mdnode`
//
// updated parameters:
//
//   - `mindeg`: new minimum key after degree update
//   - `(superwght, bd)`: supernodes and their bounds
//   - `(deghead, lk)`: degree lists
//   - `marker`: the hashes of the nodes of the reachable set (see `mdelim`),
//     then tags; the hash buckets share `deghead` with the degree lists
//     (empty on output)
//   - `(marker, tag)`: marker vector
static void MDF(mdupdate)(
        V mdnode,
        V rchsze,
        V delta,
        V swght,
        V fwght,
        MDF(mdlist) *ls,
        V *iw,
        V *superwght,
        MDF(mdbound) *bd,
        V *deghead,
        MDF(mdlink) *lk,
        V *wext,
        I *marker,
        I *tagp,
        V neqns,
        V *mindegp,
        int external,
        int exact,
        V offset,
        V wleft,
        V mwght) {
    I tag = *tagp; V mindeg = *mindegp;

    // the reachable set is `iw[rstart:rstop]`
    E rstart = ls[mdnode].pe; E rstop = rstart + (E) rchsze - 1;

    // for each hash bucket of the reachable set, do the following...

    for (E r = rstart; r <= rstop; r++) {
        // (the nodes eliminated with `mdnode` have no bucket)
        V hash = lk[iw[r]].prev;
        V head = hash > 0 ? deghead[hash] : 0;

        // take the first node of the bucket, and empty it (`inode` stays 0
        // if it is empty, or was taken before)
        V inode = 0;

        if (head < 0) {
            inode = -head; deghead[hash] = 0;
        } else if (head > 0 && lk[head].prev > 0) {
            inode = lk[head].prev; lk[head].prev = -hash;
        }

        // for each node `inode` in the bucket, do the following...
        while (inode != 0 && lk[inode].next != 0) {
            // find the first node `jnode` after `inode` whose hash value and
            // list lengths match, with `jlast` before it: only then are the
            // lists compared
            // (the hash of `inode` is read once: a merge overwrites it)
            V jlast = inode; V jnode = lk[inode].next; I ihash = marker[inode];

            while (jnode != 0 && !(marker[jnode] == ihash && ls[jnode].len == ls[inode].len && ls[jnode].elen == ls[inode].elen)) {
                jlast = jnode; jnode = lk[jnode].next;
            }

            if (jnode != 0) {
                // mark the quotient neighbors of `inode`
                tag += 1;
                E pstart = ls[inode].pe;
                E pstop = pstart + (E) ls[inode].len - 1;

                for (E p = pstart; p <= pstop; p++) {
                    marker[iw[p]] = tag;
                }

                // for each node `jnode` from there on in the bucket, do the
                // following...

                while (jnode != 0) {
                    V jnext = lk[jnode].next;
                    int same = marker[jnode] == ihash && ls[jnode].len == ls[inode].len && ls[jnode].elen == ls[inode].elen;

                    if (same) {
                        E qstart = ls[jnode].pe;
                        E qstop = qstart + (E) ls[jnode].len - 1;

                        for (E q = qstart; q <= qstop; q++) {

                            if (marker[iw[q]] != tag) {
                                same = 0;
                                break;
                            }
                        }
                    }

                    if (same) {
                        // `jnode` is indistinguishable from `inode`: merge
                        // them into a new supernode, and remove `jnode` from
                        // the bucket. `jnode` is a neighbor of `inode` that
                        // is no longer external: the old bound of `inode`
                        // loses its weight
                        bd[inode].degree -= superwght[jnode];
                        superwght[inode] += superwght[jnode]; superwght[jnode] = 0;
                        lk[jnode].next = -inode;
                        ls[jnode].len = 0; ls[jnode].elen = 0;
                        lk[jlast].next = jnext;
                    } else {
                        jlast = jnode;
                    }

                    jnode = jnext;
                }
            }

            inode = lk[inode].next;
        }
    }

    // the other nodes lose the nodes eliminated with `mdnode`, and its false
    // twins, as they lose `mdnode`. The floor of the eager pass is that of
    // `mdnode`, without the nodes eliminated with it: the pass takes the
    // nodes whose key is below `max(delta - swght + 1, 0) + w(u) - 1`, that
    // is, whose bound is below `efloor + w(u) - 1`
    V efloor = MD_MAX((V) -1, delta - swght);

    // the upper bounds are at most the weight of the nodes left, less the
    // nodes eliminated now
    wleft -= swght + fwght + mwght;
    swght += mwght + fwght;

    // for each principal node in the reachable set, assign its bound. With
    // bd, return it to the degree structure at once; with external
    // bd, chain the nodes for the eager pass through `lk[].next`, in order,
    // and the others in a second chain
    V zhead = 0; V ztail = 0; V ohead = 0; V otail = 0;

    for (E r = rstart; r <= rstop; r++) {
        V rnode = iw[r]; V rwght = superwght[rnode];

        if (rwght > 0) {
            lk[rnode].prev = lk[rnode].next = 0;
            V lo = delta - rwght + wext[rnode];
            V hi = MD_MIN(lo + bd[rnode].extlen, wleft - rwght);

            if (!exact) {
                // the approximate degree of AMD (tightened): with it the
                // node is exact
                lo = hi;
            } else {
                // a supernode lost at most `swght` neighbors, besides the
                // nodes merged into it (see above)
                lo = MD_MAX(lo, bd[rnode].degree - swght);
            }

            bd[rnode].degree = lo; bd[rnode].extlen = hi;

            if (!external) {
                V key = MDF(mdkey)(lo, rwght, external);
                mindeg = MDF(mdinsert)(key, mindeg, rnode, lo == hi, deghead, lk, offset);
            } else if (lo < hi && lo < efloor + rwght - 1) {
                if (ztail == 0) {
                    zhead = rnode;
                } else {
                    lk[ztail].next = rnode;
                }

                ztail = rnode;
            } else {
                if (otail == 0) {
                    ohead = rnode;
                } else {
                    lk[otail].next = rnode;
                }

                otail = rnode;
            }
        }
    }

    // the eager pass
    if (zhead > 0) {
        MDF(mdrecompute)(zhead, mdnode, ls, iw,
            superwght, bd, deghead, lk, marker,
            &tag, neqns, &mindeg, external, offset);
    }

    // with external bd, return the other nodes to the degree structure
    // (the eager pass leaves their links alone: they are in no list)
    V rnode = ohead;

    while (rnode > 0) {
        V rnext = lk[rnode].next;
        V key = MDF(mdkey)(bd[rnode].degree, superwght[rnode], external);
        mindeg = MDF(mdinsert)(key, mindeg, rnode, bd[rnode].degree == bd[rnode].extlen, deghead, lk, offset);
        rnode = rnext;
    }

    *mindegp = mindeg; *tagp = tag;
}

// This routine recomputes one group of the nodes with key `key` that are not
// exact: the run of nodes at the head of their list whose most recent element
// is that of the first (`mdrecompute`). The run is the whole group, since a
// list of such nodes is a sequence of whole groups: nodes enter it only at the
// end of an elimination (`mdupdate`), at its head, all with the pivot as their
// most recent element, which no node gains later; and they leave it without
// separating the others. Returns the new minimum key and the tag.
static void MDF(mdvisit)(
        V key,
        MDF(mdlist) *ls,
        V *iw,
        V *superwght,
        MDF(mdbound) *bd,
        V *deghead,
        MDF(mdlink) *lk,
        I *marker,
        I *tagp,
        V neqns,
        int external,
        V offset,
        V *mindegp) {
    I tag = *tagp; V mindeg = key;

    // take the run at the head of the list: the nodes whose most recent
    // element is that of the first, and the one node after them, are read.
    // Their links back are cleared, and the node after the run becomes the
    // head of the list
    V head = deghead[key + offset];
    V elmnt = iw[ls[head].pe + (E) ls[head].elen - 1];
    V tail = head; V node = lk[head].next; int same = 1;
    md_prefetch(ls, head); md_prefetch(bd, head);
    lk[head].prev = 0;

    while (node > 0 && same) {
        // ask for what the next node needs here
        V nxnode = lk[node].next;
        md_prefetch(ls, nxnode);
        same = iw[ls[node].pe + (E) ls[node].elen - 1] == elmnt;

        if (same) {
            // and what this one needs in its recomputation
            md_prefetch(ls, node); md_prefetch(bd, node);
            lk[node].prev = 0; tail = node; node = nxnode;
        }
    }

    lk[tail].next = 0; deghead[key + offset] = node;

    if (node > 0) {
        lk[node].prev = -(key + offset);
    }

    MDF(mdrecompute)(head, elmnt, ls, iw,
        superwght, bd, deghead, lk, marker,
        &tag, neqns, &mindeg, external, offset);

    *mindegp = mindeg; *tagp = tag;
}

// This routine recomputes the external degrees of the nodes of the chain that
// starts at `zhead` and is linked by `lk[].next`, whose most recent element is
// `elmnt`. The nodes of `elmnt` are marked (its merged and eliminated nodes
// leave its list), the list of each other element of the nodes is scanned
// once and partitioned in place, its nodes outside `elmnt` first, and the
// external degree of each node is the weight of
// `elmnt` and of the union of these nodes and of its uneliminated neighbors,
// minus its own weight. The nodes become exact and are
// inserted into the degree lists. Returns the new minimum key and the tag.
//
// The elements in the lists of all the nodes (the core) are united once, as
// they are scanned, so each node only adds its other elements. This keeps
// groups whose nodes share many overlapping elements cheap.
//
// working arrays:
//
//   - `extlen`: the list of each element `f` is partitioned: its `extlen[f]`
//     nodes outside `elmnt` come first, in order, then its nodes in `elmnt`.
//     Merged and eliminated nodes are dropped, so its length can shrink.
//   - `marker`: the nodes of `elmnt` are marked `etag`; while the elements
//     are counted, `marker[f] - base` is the number of nodes that list `f`;
//     the core and the nodes of its lists are marked `ctag`, the other
//     elements `stag`, and the union of each node `utag`.
static void MDF(mdrecompute)(
        V zhead,
        V elmnt,
        MDF(mdlist) *ls,
        V *iw,
        V *superwght,
        MDF(mdbound) *bd,
        V *deghead,
        MDF(mdlink) *lk,
        I *marker,
        I *tagp,
        V neqns,
        V *mindegp,
        int external,
        V offset) {
    I tag = *tagp; V mindeg = *mindegp;
    (void) neqns;

    // mark the nodes of `elmnt`, and drop its merged and eliminated nodes
    // from its list, as the other lists are below (the writes trail the
    // reads)
    tag += 1; I etag = tag;
    E estart = ls[elmnt].pe;
    E estop = estart + (E) ls[elmnt].len - 1;
    E pkeep = estart;

    for (E j = estart; j <= estop; j++) {
        V node = iw[j];

        if (superwght[node] > 0) {
            marker[node] = etag; iw[pkeep] = node; pkeep += 1;
        }
    }

    ls[elmnt].len = (V) (pkeep - estart);

    // count the nodes of the group
    int64_t gsize = 0; V znode = zhead;

    while (znode > 0) {
        gsize += 1; znode = lk[znode].next;
    }

    // mark the other elements of the nodes with the number of nodes that list
    // them, `marker[f] - base` (elements and nodes are marked in the same
    // vector: an element is never an uneliminated node)
    tag += 1; I base = tag; tag += (I) gsize;

    znode = zhead;

    while (znode > 0) {
        V znext = lk[znode].next;
        E p1 = ls[znode].pe;
        E p2 = p1 + (E) ls[znode].elen - 1;

        for (E p = p1; p <= p2; p++) {
            V f = iw[p];

            if (f != elmnt) {
                if (marker[f] <= base) {
                    marker[f] = base + 1;
                } else {
                    marker[f] += 1;
                }
            }
        }

        znode = znext;
    }

    // scan each other element of the nodes once, and partition its list. The
    // elements listed by every node of the group (the core) are marked
    // `ctag`, and the union of their nodes outside `elmnt`, also marked
    // `ctag`, is taken once here: its weight is `cwght`
    tag += 1; I stag = tag; tag += 1; I ctag = tag;
    I full = base + (I) gsize; V cwght = 0;

    znode = zhead;

    while (znode > 0) {
        V znext = lk[znode].next;
        E p1 = ls[znode].pe;
        E p2 = p1 + (E) ls[znode].elen - 1;

        for (E p = p1; p <= p2; p++) {
            V f = iw[p];

            if (f != elmnt && base < marker[f] && marker[f] <= full) {
                int core = marker[f] == full;

                if (core) {
                    marker[f] = ctag;
                } else {
                    marker[f] = stag;
                }

                // the nodes outside `elmnt` go to the front of the list
                // (`pout` is the next position for them, and `pin` for the
                // nodes in `elmnt`), and merged and eliminated nodes are
                // dropped
                E jstart = ls[f].pe;
                E jstop = jstart + (E) ls[f].len - 1;
                E pout = jstart; E pin = jstart;

                for (E j = jstart; j <= jstop; j++) {
                    V node = iw[j]; V wght = superwght[node];

                    if (wght > 0) {
                        if (marker[node] != etag) {
                            iw[pin] = iw[pout]; iw[pout] = node;
                            pout += 1; pin += 1;

                            if (core && marker[node] != ctag) {
                                marker[node] = ctag; cwght += wght;
                            }
                        } else {
                            iw[pin] = node; pin += 1;
                        }
                    }
                }

                ls[f].len = (V) (pin - jstart); bd[f].extlen = (V) (pout - jstart);
            }
        }

        znode = znext;
    }

    // for each node, take the union of the nodes outside `elmnt` of its
    // elements, and of its uneliminated neighbors
    V ewght = bd[elmnt].degree;

    znode = zhead;

    while (znode > 0) {
        V znext = lk[znode].next;
        tag += 1; I utag = tag; V deg = cwght;
        E p1 = ls[znode].pe;
        E p2 = p1 + (E) ls[znode].elen - 1;
        E p4 = p1 + (E) ls[znode].len - 1;

        for (E p = p1; p <= p2; p++) {
            V f = iw[p];

            if (f != elmnt && marker[f] != ctag) {
                E qstart = ls[f].pe;
                E qstop = qstart + (E) bd[f].extlen - 1;

                for (E q = qstart; q <= qstop; q++) {
                    V node = iw[q];

                    if (marker[node] != utag && marker[node] != ctag) {
                        marker[node] = utag; deg += superwght[node];
                    }
                }
            }
        }

        for (E p = p2 + 1; p <= p4; p++) {
            V node = iw[p]; V wght = superwght[node];

            if (wght > 0 && marker[node] != etag && marker[node] != utag && marker[node] != ctag) {
                marker[node] = utag; deg += wght;
            }
        }

        deg += ewght - superwght[znode];
        bd[znode].degree = deg; bd[znode].extlen = deg;
        V key = MDF(mdkey)(deg, superwght[znode], external);
        mindeg = MDF(mdinsert)(key, mindeg, znode, 1, deghead, lk, offset);
        znode = znext;
    }

    *mindegp = mindeg; *tagp = tag;
}

// This routine removes `node` from the degree lists.
static void MDF(mdremove)(
        V node,
        V *deghead,
        MDF(mdlink) *lk,
        V offset) {
    V pvnode = lk[node].prev;
    (void) offset;

    if (pvnode != 0) {
        V nxnode = lk[node].next;

        if (nxnode > 0) {
            lk[nxnode].prev = pvnode;
        }

        if (pvnode > 0) {
            lk[pvnode].next = nxnode;
        } else {
            deghead[-pvnode] = nxnode;
        }

        lk[node].prev = 0;
    }
}

// This routine inserts `node` into the exact (`isexact`) or other degree
// list with key `key`, and returns the new minimum key.
static V MDF(mdinsert)(
        V key,
        V mindeg,
        V node,
        int isexact,
        V *deghead,
        MDF(mdlink) *lk,
        V offset) {
    V index = key;

    if (!isexact) {
        index += offset;
    }

    V firstnode = deghead[index];
    deghead[index] = node;
    lk[node].next = firstnode;
    lk[node].prev = -index;

    if (firstnode > 0) {
        lk[firstnode].prev = node;
    }

    return MD_MIN(key, mindeg);
}

// the key of a node: its external degree plus 1, or its degree plus 1
static V MDF(mdkey)(V deg, V wght, int external) {
    V key;

    if (external) {
        key = deg + 1;
    } else {
        key = deg + wght;
    }

    return key;
}

// the weight of `node`: `vwght[node]`, or 1 if there are no weights
static V MDF(mdvwght)(const V *vwght, V node) {
    V wght = 1;

    if (vwght != NULL) {
        wght = vwght[node];
    }

    return wght;
}

// This routine compresses the quotient graph storage `iw`, releasing the
// space used by absorbed elements, merged nodes, and purged entries. The
// first entry of each list is marked in a bitmap, so the released space is
// skipped 64 entries at a time. Returns the new value of `pfree`.
//
// input parameters:
//
//   - `neqns`: number of equations
//
// updated parameters:
//
//   - `(ls, iw)`: quotient graph storage (the lists of length 0 are released)
//   - `pfree`: the quotient graph is stored in `iw[1:pfree - 1]`
//
// working arrays:
//
//   - `heads`: the bitmap, of at least `cld(pfree - 1, 64)` words
static E MDF(mdcompress)(
        V neqns,
        MDF(mdlist) *ls,
        V *iw,
        E pfree,
        uint64_t *heads) {
    int64_t nheads = ((int64_t) pfree - 1 + 63) / 64;

    for (int64_t w = 1; w <= nheads; w++) {
        heads[w] = 0;
    }

    // store `-node` in the first entry of the list of each node, saving the
    // entry in `ls[node].pe`, and mark the entry in `heads`
    for (V node = 1; node <= neqns; node++) {
        if (ls[node].len > 0) {
            E p = ls[node].pe;
            ls[node].pe = (E) iw[p];
            iw[p] = -node;
            int64_t i = (int64_t) p - 1;
            heads[(i >> 6) + 1] |= (uint64_t) 1 << (i & 63);
        }
    }

    // move the lists to the front of `iw`, in order
    E pdst = 1;

    for (int64_t w = 1; w <= nheads; w++) {
        uint64_t bits = heads[w];

        while (bits != 0) {
            E psrc = (E) (((w - 1) << 6) + md_ctz(bits) + 1);
            bits &= bits - 1;
            V node = -iw[psrc]; psrc += 1;
            iw[pdst] = (V) ls[node].pe; ls[node].pe = pdst; pdst += 1;

            for (V k = 2; k <= ls[node].len; k++) {
                iw[pdst] = iw[psrc]; pdst += 1; psrc += 1;
            }
        }
    }

    return pdst;
}

// This routine computes the ordering. On input, `lk[node].next` is
// `-(neqns + rank)` for a principal node, the `rank`-th supernode eliminated,
// and `-parent` for a node merged into another (or eliminated with it). The
// nodes of each supernode are counted from these trees, and the supernodes laid
// out in the order of their ranks: the principal first, then its other nodes in
// increasing order. On output, `lk[node].next` is the position of `node`.
//
// working arrays:
//
//   - `lk[node].prev`: for a principal, the number of nodes in its
//     supernode, then the next position in it
//   - `bd[rank].degree`: for a rank, the size of its supernode, then its
//     first position
static void MDF(mdnumber)(V neqns, MDF(mdlink) *lk, MDF(mdbound) *bd) {
    for (V node = 1; node <= neqns; node++) {
        lk[node].prev = 0;
    }

    // count the nodes of each supernode, pointing every merged node at its
    // principal (path compression)
    V nrank = 0;

    for (V node = 1; node <= neqns; node++) {
        V x = -lk[node].next;

        if (x > neqns) {
            lk[node].prev += 1; nrank = MD_MAX(nrank, x - neqns);
        } else {
            V root = x;

            while (-lk[root].next <= neqns) {
                root = -lk[root].next;
            }

            V j = node;

            while (j != root) {
                V k = -lk[j].next; lk[j].next = -root; j = k;
            }

            lk[root].prev += 1;
        }
    }

    // the first position of each rank
    for (V node = 1; node <= neqns; node++) {
        V x = -lk[node].next;

        if (x > neqns) {
            bd[x - neqns].degree = lk[node].prev;
        }
    }

    V pos = 1;

    for (V r = 1; r <= nrank; r++) {
        V sz = bd[r].degree; bd[r].degree = pos; pos += sz;
    }

    // the principals, then the other nodes in increasing order
    for (V node = 1; node <= neqns; node++) {
        V x = -lk[node].next;

        if (x > neqns) {
            lk[node].prev = lk[node].next = bd[x - neqns].degree;
        }
    }

    for (V node = 1; node <= neqns; node++) {
        V x = -lk[node].next;

        if (x > 0) {
            lk[node].next = lk[x].prev += 1;
        }
    }
}
