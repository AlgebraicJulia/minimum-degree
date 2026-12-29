/* C entry point for the Fortran 77 routines AMDEXA and AMDTRU of netlib linalg/amd
   (Amestoy, Davis and Duff), which share one interface. They are not included in
   this repository; build.sh downloads them from netlib. They have no dense rows, so
   they are handled as AMD handles them (../csrc/dense.h; alpha as AMD's
   Control [AMD_DENSE]).

   which = 1: AMDEXA, 2: AMDTRU.  xadj0, adj0: 0-based symmetric adjacency without
   self loops.  perm (output): perm [k] = i, the k-th pivot (0-based).
   The arrays are allocated and touched first; *seconds is the time to select the
   dense rows, copy the rest of the graph into the routine's arrays, run it, and
   form the order.  Returns 0 on success. */
#include <stdlib.h>
#include <stdint.h>
#include <limits.h>
#include <time.h>
#include "../csrc/dense.h"

static double now (void)
{
    struct timespec t ; clock_gettime (CLOCK_MONOTONIC, &t) ;
    return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec ;
}

typedef int64_t F ;   /* the Fortran is compiled with -fdefault-integer-8 */
#define ARGS F*, F*, F*, F*, F*, F*, F*, F*, F*, F*, F*, F*, F*, F*, F*
extern void amdexa_ (ARGS) ;
extern void amdtru_ (ARGS) ;

__attribute__((visibility("default")))
int amdnl_order (int which, int64_t n64, const int64_t *xadj0, const int64_t *adj0, int64_t *perm, double *seconds,
                 double alpha)
{
    F n = (F) n64 ;
    F nnz = (F) xadj0 [n] ;
    F iwlen = nnz + nnz / 5 + 2 * n + 1, ncmpa = 0, iovflo = INT64_MAX ;
    F *iw = malloc (sizeof (F) * iwlen), *ws = malloc (sizeof (F) * (13 * n + 1)) ;
    if (!iw || !ws) { free (iw) ; free (ws) ; return -1 ; }
    F *pe = ws, *len = ws + n, *nv = ws + 2*n, *next = ws + 3*n, *last = ws + 4*n,
      *head = ws + 5*n, *elen = ws + 6*n, *degree = ws + 7*n, *w = ws + 8*n,
      *new = ws + 10*n, *old = ws + 11*n, *x = ws + 12*n ;
    for (F p = 0 ; p < iwlen ; p++) iw [p] = 0 ;
    for (F i = 0 ; i < 13 * n + 1 ; i++) ws [i] = 0 ;
    if (which != 1 && which != 2) { free (iw) ; free (ws) ; return -2 ; }
    double t0 = now () ;
    F k = dense_split (n, xadj0, alpha, new, old) ;
    F pfree = dense_copy (n, k, xadj0, adj0, new, old, 1, x, iw) + 1 ;
    for (F i = 0 ; i < k ; i++) { pe [i] = x [i] ; len [i] = x [i+1] - x [i] ; }
    F nk = k ;           /* a copy, for the Fortran to read */
    if (k > 0)
    {
        if (which == 1) amdexa_ (&nk, pe, iw, len, &iwlen, &pfree, nv, next, last, head, elen, degree, &ncmpa, w, &iovflo) ;
        else            amdtru_ (&nk, pe, iw, len, &iwlen, &pfree, nv, next, last, head, elen, degree, &ncmpa, w, &iovflo) ;
    }
    dense_perm (n, k, last, 1, new, old, perm) ;
    *seconds = now () - t0 ;
    free (iw) ; free (ws) ;
    return 0 ;
}
