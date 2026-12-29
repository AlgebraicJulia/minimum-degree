/* Liu's multiple minimum degree (MMD), as GENMMD from SPARSPAK translated to C in
   METIS 5.2.1 (libmetis/mmd.c, unmodified, Apache-2.0: see METIS-LICENSE), with
   64-bit integers. delta is the tolerance for multiple elimination; we use 0, as
   SuperLU does. GENMMD has no dense rows, so they are handled as AMD handles them
   (dense.h; alpha as AMD's Control [AMD_DENSE]). The arrays are allocated and touched
   first; *seconds is the time to select the dense rows, copy the rest of the graph
   into GENMMD's 1-based arrays, run it, and form the order.
   xadj, adjncy: 0-based symmetric adjacency without self loops.
   perm (output): perm [k] = i, the k-th pivot.  Returns 0 on success. */
#include "metislib.h"
#include "dense.h"
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now (void)
{
    struct timespec t ; clock_gettime (CLOCK_MONOTONIC, &t) ;
    return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec ;
}

__attribute__((visibility("default")))
int mmdo_order (idx_t n, const idx_t *xadj, const idx_t *adjncy, idx_t *perm, double *seconds, idx_t delta,
                double alpha)
{
    idx_t nnz = xadj [n] ;
    idx_t *x = malloc (sizeof (idx_t) * (n + 1)) ;
    idx_t *a = malloc (sizeof (idx_t) * (nnz > 0 ? nnz : 1)) ;
    idx_t *ws = malloc (sizeof (idx_t) * 8 * (n + 5)) ;
    if (!x || !a || !ws) { free (x) ; free (a) ; free (ws) ; return -1 ; }
    idx_t *invp = ws, *pm = ws + (n + 5), *head = ws + 2 * (n + 5), *qsize = ws + 3 * (n + 5),
          *list = ws + 4 * (n + 5), *marker = ws + 5 * (n + 5), *new = ws + 6 * (n + 5),
          *old = ws + 7 * (n + 5) ;
    /* touch the workspace once, so that page faults are not timed */
    memset (x, 0, sizeof (idx_t) * (n + 1)) ;
    memset (a, 0, sizeof (idx_t) * (nnz > 0 ? nnz : 1)) ;
    memset (ws, 0, sizeof (idx_t) * 8 * (n + 5)) ;
    idx_t maxint = INT64_MAX - n - 1, ncsub = 0 ;   /* GENMMD adds up to n to its tag */
    double t0 = now () ;
    idx_t k = dense_split (n, xadj, alpha, new, old) ;
    dense_copy (n, k, xadj, adjncy, new, old, 1, x, a) ;
    if (k > 0) genmmd (k, x, a, invp, pm, delta, head, qsize, list, marker, maxint, &ncsub) ;
    dense_perm (n, k, pm, 1, new, old, perm) ;
    *seconds = now () - t0 ;
    free (x) ; free (a) ; free (ws) ;
    return 0 ;
}
