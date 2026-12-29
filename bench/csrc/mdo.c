/* Driver for the C implementation of the exact minimum degree algorithm
   (https://github.com/AlgebraicJulia/minimum-degree, c/md.c), timed as amdo.c
   times AMD: the working arrays are allocated as md_order allocates them, and
   touched, before the clock starts; *seconds is the time to select the dense
   nodes, copy the graph into the arrays and compute the order. md.c is compiled
   into this file, unmodified, so that the driver can reach its internal
   routines; the path to it is set by the Makefile (-I).

   All integers are 64-bit, as in md_l_order.
   xadj, adjncy: 0-based symmetric adjacency without repeated entries.
   invp (output): invp [v] = position of vertex v.  Returns MD_OK (0) on success. */
#include "md.c"
#include <time.h>

static double now (void)
{
    struct timespec t ; clock_gettime (CLOCK_MONOTONIC, &t) ;
    return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec ;
}

/* malloc, and write every byte, so that page faults are not timed (calloc may
   map zero pages lazily) */
static void *alloc_touched (size_t count, size_t size)
{
    void *p = md_malloc (count, size) ;
    if (p != NULL) memset (p, 0, count * size) ;
    return p ;
}
#define ALLOC(T, k) ((T *) alloc_touched ((size_t) (k), sizeof (T)))

__attribute__((visibility("default")))
int mdo_order (int64_t n, const int64_t *xadj, const int64_t *adjncy, int64_t *invp,
               int external, int exact, double dense, int mass, int twin, int compress,
               double *seconds)
{
    int64_t total, iwlen ;
    int status = md_valid_int64_t (n, NULL, xadj, adjncy, &total, &iwlen) ;
    if (status != MD_OK) return status ;
    /* the path of md_l_order: 64-bit vertices, positions and tags */

    /* as md_64 allocates them */
    int64_t *marker = ALLOC (int64_t, n + 1), *superwght = ALLOC (int64_t, n + 1),
        *deghead = ALLOC (int64_t, 2 * (total + 1) + 1), *wext = ALLOC (int64_t, n + 1),
        *iw = ALLOC (int64_t, iwlen + 1) ;
    mdbound_64 *bd = ALLOC (mdbound_64, n + 1) ;
    mdlink_64 *lk = ALLOC (mdlink_64, n + 1) ;
    mdlist_64 *ls = ALLOC (mdlist_64, n + 1) ;
    uint64_t *heads = ALLOC (uint64_t, (iwlen + 63) / 64 + 1) ;

    if (!marker || !superwght || !bd || !deghead || !lk || !wext || !ls || !iw || !heads)
    {
        status = MD_OUT_OF_MEMORY ;
    }

    if (status == MD_OK)
    {
        /* timed: selecting the dense nodes, copying the graph, and ordering */
        double t0 = now () ;
        int64_t ndense = mdndense_64 (marker, n, xadj, adjncy, dense) ;
        md_impl_64 (marker, superwght, bd, deghead, lk, wext, ls, iw, iwlen, heads,
            total, n, external, exact, mass, twin, compress, NULL, xadj, adjncy, ndense) ;
        *seconds = now () - t0 ;

        for (int64_t node = 1 ; node <= n ; node++) invp [node - 1] = lk [node].next - 1 ;
    }

    free (marker) ; free (superwght) ; free (bd) ; free (deghead) ; free (lk) ; free (wext) ;
    free (ls) ; free (iw) ; free (heads) ;
    return status ;
}
