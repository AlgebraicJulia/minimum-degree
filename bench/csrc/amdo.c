/* SuiteSparse AMD 3.3.4, unmodified AMD_2 built as amd_l2 (-DDLONG, 64-bit integers), with AMD's default
   controls (dense 10, aggressive absorption on). The arrays are allocated first;
   *seconds is the time to copy the input into AMD's arrays and run AMD_2, which
   also computes the postordered permutation.
   xadj, adjncy: 0-based symmetric adjacency without self loops.
   perm (output): perm [k] = i, the k-th pivot.  Returns 0 on success. */
#include "amd_internal.h"
#include <stdlib.h>
#include <time.h>

static double now (void)
{
    struct timespec t ; clock_gettime (CLOCK_MONOTONIC, &t) ;
    return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec ;
}

__attribute__((visibility("default")))
int amdo_order (Int n, const Int *xadj, const Int *adjncy, Int *perm, double *seconds, double dense)
{
    Int nnz = xadj [n] ;
    Int iwlen = nnz + nnz / 5 + n ;          /* as in AMD_1: elbow room nnz/5 + n */
    if (iwlen < nnz + n) iwlen = nnz + n ;
    Int *Iw = malloc (sizeof (Int) * iwlen) ;
    Int *ws = malloc (sizeof (Int) * 9 * n) ;
    if (!Iw || !ws) { free (Iw) ; free (ws) ; return -1 ; }
    Int *Pe = ws, *Len = ws + n, *Nv = ws + 2*n, *Pinv = ws + 3*n,
        *Head = ws + 4*n, *Elen = ws + 5*n, *Degree = ws + 6*n, *W = ws + 7*n ;
    double Control [AMD_CONTROL], Info [AMD_INFO] ;
    for (int k = 0 ; k < AMD_CONTROL ; k++) Control [k] = 0 ;
    for (int k = 0 ; k < AMD_INFO ; k++) Info [k] = 0 ;
    Control [AMD_DENSE] = dense ;    /* AMD_DEFAULT_DENSE (10); negative: no dense rows */
    Control [AMD_AGGRESSIVE] = AMD_DEFAULT_AGGRESSIVE ;
    /* touch the workspace once, so that page faults are not timed */
    for (Int p = 0 ; p < iwlen ; p++) Iw [p] = 0 ;
    for (Int i = 0 ; i < 9 * n ; i++) ws [i] = 0 ;
    double t0 = now () ;
    for (Int i = 0 ; i < n ; i++)
    {
        Pe [i] = xadj [i] ;
        Len [i] = xadj [i+1] - xadj [i] ;
    }
    for (Int p = 0 ; p < nnz ; p++) Iw [p] = adjncy [p] ;
    AMD_2 (n, Pe, Iw, Len, iwlen, nnz, Nv, Pinv, perm, Head, Elen, Degree, W, Control, Info) ;
    *seconds = now () - t0 ;
    free (Iw) ; free (ws) ;
    return 0 ;
}
