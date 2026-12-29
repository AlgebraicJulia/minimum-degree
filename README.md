# minimum-degree

The exact minimum degree algorithm, in C, with a Python wrapper. The function
`md` computes a minimum degree permutation of a graph with n vertices and m
edges in O(mn) time and O(m + n) space. It returns the inverse permutation
`invp`: `invp[v]` is the position of vertex `v`.

## Python

    md(xadj, adjncy=None, vwght=None, *, external=True, dense=10.0, mass=True, twin=False,
       compress=False, exact=True)

The package needs NumPy (and SciPy, for sparse matrices), and a C compiler
to build the library. From this directory:

```sh
pip install ./python
```

```python
>>> import numpy as np, scipy.sparse
>>> from minimum_degree import md, check
>>> xadj = [0, 1, 4, 9, 10, 12, 15, 18, 20]
>>> adjncy = [1, 0, 2, 5, 1, 3, 5, 6, 7, 2, 5, 6, 1, 2, 4, 2, 4, 7, 2, 6]
>>> md(xadj, adjncy)
array([1, 2, 6, 0, 4, 3, 5, 7])
>>> a = scipy.sparse.csr_matrix((np.ones(20), adjncy, xadj))
>>> md(a)                       # the graph of A + A^T
array([1, 2, 6, 0, 4, 3, 5, 7])
>>> perm = np.argsort(md(a))    # the permutation
```

Indices start at 0. Tests: `python python/tests/test_md.py`.

## C

    int md_order(neqns, vwght, xadj, adjncy, invp, options)     /* 32-bit integers */
    int md_l_order(neqns, vwght, xadj, adjncy, invp, options)   /* 64-bit integers */

```sh
cd c
make          # libmd.a, and libmd.so (libmd.dylib on macOS)
make test     # builds and runs example.c
```

Or compile `md.c` with the rest of a program (`cc -O3 -c md.c`, and link
with `-lm`). With MSVC, build a DLL with `cl /O2 /LD /DMD_BUILD_DLL md.c`,
and compile programs that use it with `/DMD_USE_DLL`.

```c
#include "md.h"

int32_t xadj[9] = {0, 1, 4, 9, 10, 12, 15, 18, 20};
int32_t adjncy[20] = {1, 0, 2, 5, 1, 3, 5, 6, 7, 2, 5, 6, 1, 2, 4, 2, 4, 7, 2, 6};
int32_t invp[8];
int status = md_order(8, NULL, xadj, adjncy, invp, NULL);   /* MD_OK */
/* invp = {1, 2, 6, 0, 4, 3, 5, 7} */
```

Indices start at 0. `md_order` returns `MD_TOO_LARGE` when 32 bits do not
suffice. The functions return `MD_OK`, `MD_INVALID`, `MD_TOO_LARGE` or
`MD_OUT_OF_MEMORY`.

`md_order` checks its vectors, but not that the graph is symmetric, with no
repeated entries; `md_check` (`md_l_check`) checks that too, in O(m + n) time.

## Parameters

  - `neqns`: the number of vertices (in Python, `len(xadj) - 1`)
  - `vwght`: vertex weights, positive integers; a vertex of weight w stands
    for w indistinguishable vertices (default 1; in C, `NULL`)
  - `xadj`, `adjncy`: the graph; the neighbors of `v` are
    `adjncy[xadj[v]:xadj[v + 1] - 1]`, and self loops are ignored. Each edge
    appears in both directions, and at most once in each. In Python, a
    square SciPy sparse matrix may be given instead, with `adjncy` omitted:
    the graph is that of its pattern plus its transpose
  - `external`: minimize the external degree instead of the degree
  - `dense`: vertices with more than `max(16, dense * sqrt(neqns))` neighbors
    (other than themselves) are dense, and are removed from the graph and
    ordered last, as AMD does (a negative value disables this). The ordering
    is then exact for the graph without them
  - `mass`: mass elimination
  - `twin`: false-twin detection
  - `compress`: merge the vertices with the same closed neighborhood first
  - `exact`: exact degrees (the default); otherwise the approximate degrees
    of AMD (with `external`; without it, those of its variant AMDATR): upper
    bounds that are never recomputed. They are slightly tighter than AMD's:
    its second bound, the old degree plus the new element, here also drops
    the pivot, so the ordering can differ from AMD's beyond ties

In C, `invp` receives the inverse permutation, and `options` points to an
`md_options` whose fields are the last six parameters (`NULL` for the
defaults; see `md_defaults` in `md.h`).

## Benchmarks

`bench/` has the scripts and raw results behind the experiments of the paper *Minimum Degree
Orderings in Linear Space and Conditionally Optimal Time* (R. Samuelson, I. Kadosh, J. Fairbanks);
see `bench/README.md`. The paper reports version 1.0.0.

## License

MIT (`LICENSE`). `bench/csrc/` includes files of SuiteSparse AMD (BSD-3-Clause, `AMD-LICENSE`) and
METIS (Apache-2.0, `METIS-LICENSE`), used by the benchmarks only.
