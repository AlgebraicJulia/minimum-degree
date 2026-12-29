/* Minimal stand-in for METIS's metislib.h, enough to compile libmetis/mmd.c
   (METIS 5.2.1, Apache-2.0, see METIS-LICENSE) on its own, with 64-bit integers. */
#ifndef MDBENCH_METISLIB_H
#define MDBENCH_METISLIB_H
#include <stdint.h>
typedef int64_t idx_t;
#define gk_min(a, b) ((a) <= (b) ? (a) : (b))
void genmmd (idx_t neqns, idx_t *xadj, idx_t *adjncy, idx_t *invp, idx_t *perm,
             idx_t delta, idx_t *head, idx_t *qsize, idx_t *list, idx_t *marker,
             idx_t maxint, idx_t *ncsub) ;
void mmdelm (idx_t mdeg_node, idx_t *xadj, idx_t *adjncy, idx_t *head, idx_t *forward,
             idx_t *backward, idx_t *qsize, idx_t *list, idx_t *marker, idx_t maxint, idx_t tag) ;
idx_t mmdint (idx_t neqns, idx_t *xadj, idx_t *adjncy, idx_t *head, idx_t *forward,
              idx_t *backward, idx_t *qsize, idx_t *list, idx_t *marker) ;
void mmdnum (idx_t neqns, idx_t *perm, idx_t *invp, idx_t *qsize) ;
void mmdupd (idx_t ehead, idx_t neqns, idx_t *xadj, idx_t *adjncy, idx_t delta, idx_t *mdeg,
             idx_t *head, idx_t *forward, idx_t *backward, idx_t *qsize, idx_t *list,
             idx_t *marker, idx_t maxint, idx_t *tag) ;
#endif
