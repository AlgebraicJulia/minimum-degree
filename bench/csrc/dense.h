/* AMD's dense rows, for the codes that have none of their own (AMDEXA, AMDTRU and MMD).
   As AMD_2 of SuiteSparse AMD 3.3.4 does: a vertex is dense if its degree exceeds
   max (16, alpha sqrt (n)), capped at n (if alpha < 0, n - 2: only full rows are dense).
   The dense vertices are removed from the graph, the rest is ordered, and the dense
   vertices are ordered last, in increasing order, as AMD and the C implementation order them.

   Usage, inside the timed region:
       k = dense_split (n, xadj, alpha, new, old) ;     selects the dense vertices
       nnz = dense_copy (n, k, xadj, adjncy, new, old, base, x, a) ;   copies the rest
       ... order the graph (x, a) on k vertices, giving its pivots p [0..k-1] ...
       dense_perm (n, k, p, base, new, old, perm) ;     the order of the whole graph
   new and old are workspace of n entries each. */
#ifndef BENCH_DENSE_H
#define BENCH_DENSE_H
#include <math.h>
#include <stdint.h>

/* AMD_2's threshold: the vertices of degree greater than this are dense */
static int64_t dense_threshold (int64_t n, double alpha)
{
    int64_t dense ;
    if (alpha < 0)
    {
        dense = n - 2 ;
    }
    else
    {
        double d = alpha * sqrt ((double) n) ;
        dense = d < (double) n ? (int64_t) d : n ;     /* capped first, so that the cast cannot overflow */
    }
    if (dense < 16) dense = 16 ;
    if (dense > n) dense = n ;
    return dense ;
}

/* new [v] = the index of v in the graph without the dense vertices, or -1 if v is dense;
   old [i] = the vertex of index i. Returns the number k of vertices that are not dense. */
static int64_t dense_split (int64_t n, const int64_t *xadj, double alpha, int64_t *new, int64_t *old)
{
    int64_t dense = dense_threshold (n, alpha), k = 0 ;
    for (int64_t v = 0 ; v < n ; v++)
    {
        if (xadj [v+1] - xadj [v] > dense) new [v] = -1 ;
        else { new [v] = k ; old [k++] = v ; }
    }
    return k ;
}

/* Copy the graph without its dense vertices into x (k + 1 entries) and a, with indices and
   positions counted from base (0 or 1). Returns its number of entries. With no dense vertex
   (k == n), this is a plain copy. */
static int64_t dense_copy (int64_t n, int64_t k, const int64_t *xadj, const int64_t *adjncy,
                           const int64_t *new, const int64_t *old, int64_t base, int64_t *x, int64_t *a)
{
    int64_t q = 0 ;
    if (k == n)
    {
        for (int64_t i = 0 ; i <= n ; i++) x [i] = xadj [i] + base ;
        for (int64_t p = 0 ; p < xadj [n] ; p++) a [p] = adjncy [p] + base ;
        return xadj [n] ;
    }
    for (int64_t i = 0 ; i < k ; i++)
    {
        int64_t v = old [i] ;
        x [i] = q + base ;
        for (int64_t p = xadj [v] ; p < xadj [v+1] ; p++)
        {
            int64_t w = new [adjncy [p]] ;
            if (w >= 0) a [q++] = w + base ;
        }
    }
    x [k] = q + base ;
    return q ;
}

/* perm [j] = the j-th pivot of the whole graph (0-based), from the pivots p [0..k-1] of the
   graph without the dense vertices (counted from base), followed by the dense vertices */
static void dense_perm (int64_t n, int64_t k, const int64_t *p, int64_t base,
                        const int64_t *new, const int64_t *old, int64_t *perm)
{
    for (int64_t j = 0 ; j < k ; j++) perm [j] = old [p [j] - base] ;
    for (int64_t v = 0, j = k ; v < n ; v++) if (new [v] < 0) perm [j++] = v ;
}

#endif
