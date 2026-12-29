# Benchmarks

The scripts and raw results behind the experiments of *Minimum Degree Orderings in Linear Space and
Conditionally Optimal Time* (R. Samuelson, I. Kadosh, J. Fairbanks). Run everything from this
directory.

## The paper's tables

```sh
make tables     # needs Python 3 only
```

reads the raw results in `results/2026-12-07/` and writes the three tables of the paper and the
numbers quoted in its text to `tables/`. In the data, MD, MED and MEDa are DMDTRU, DMDEXA and
DMDBAR.

## Running the codes again

```sh
make build      # compile the C code (../c), AMD, MMD and the netlib routines; Julia packages
make test       # correctness checks (under a minute)
make small      # first test set   -> results/small.jsonl
make hollinger  # third test set   -> results/hollinger.jsonl
make large      # second test set  -> results/large.jsonl (about 40 GB of matrices, hours to days)
make newtables  # tables/ from the new results
```

This needs Julia 1.10 or later (`Manifest.toml` pins the packages for 1.11, `Manifest-v1.12.toml`
for 1.12), a C compiler (`make build CC=gcc`; the default is `clang`), `gfortran`, Python 3, and
network access: matrices come from the SuiteSparse collection and www.dmsa.unipd.it, and are cached
in `data/` or in `$SSMC_DATA`. On a Slurm cluster, `sh slurm/submit.sh small|large|slow|hollinger`
runs one job per matrix, and `make merge` assembles the results.

`METHODS`, `MATRICES`, `REPS`, `LIMIT` (seconds above which a code runs only once on a matrix) and
`DENSE` (the dense-row parameter, default 10) are environment variables of `jl/run_table.jl`:

```sh
MATRICES=HB/bcsstk30,Mallya/lhr34 METHODS=AMD,MED,MD julia --project=. jl/run_table.jl out.jsonl small
```

## What is measured

All codes use 64-bit integers, set aside the same dense rows (more than max(16, 10√n) entries off
the diagonal) and are timed inside their C drivers (`csrc/mdo.c`, `amdo.c`, `mmdo.c`). The time
covers selecting the dense rows, copying the graph into the working arrays and computing the
order. The arrays are allocated and zeroed before the clock starts. Optimizing compilers may merge
the two steps into a `calloc`, and then the first access to each page falls inside the timed
interval; GCC 14.2 does this in the drivers of AMD, of our code and of MMD.

Each matrix is ordered after 21 random symmetric permutations (GUPTA1 and the second set: 5), the
same for every code, and the tables report medians. An unsymmetric matrix with a zero on its
diagonal is first permuted to a zero-free diagonal by a maximum transversal (SuiteSparse BTF), and
the pattern of A + Aᵀ is ordered. |L| comes from a symbolic factorization in `jl/Bench.jl`.

## Results

`results/2026-12-07/` has one JSON record per run: matrix, `n`, `m`, `method`, `rep`, `dense`,
`time` (seconds), `nnzL`, `flops`, `width`. The runs used commit f8fd1f4, whose C code is that of
version 1.0.0, on shared nodes of HiPerGator (University of Florida) with two AMD EPYC 75F3, GCC
14.2 at `-O3 -march=native`, and Julia 1.12.6; `machine/` has the record of each job. Orders are
deterministic, so a rerun gives the same `nnzL`; times depend on the machine.

## Licenses

`csrc/` includes SuiteSparse AMD 3.3.4 (BSD-3-Clause, `AMD-LICENSE`) and METIS 5.2.1's `mmd.c`
(Apache-2.0, `METIS-LICENSE`), both unmodified. The netlib routines AMDEXA and AMDTRU restrict
redistribution, so `netlib/build.sh` downloads them from www.netlib.org.
