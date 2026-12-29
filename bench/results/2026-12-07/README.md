Raw results of `jl/run_table.jl` at commit f8fd1f4, run by `slurm/submit.sh` on shared nodes of
HiPerGator's hpg-milan partition, one CPU per job.

- `small.jsonl`, `large.jsonl`: the first and second test sets.
- `hollinger.jsonl`: Hollinger's three macroeconomic models, every distinct pattern (g7jac: 12,
  jan99jac: 6, mark3jac: 7). The third test set is g7jac.
- `hollinger-endfront.jsonl`: which variables each code leaves to the end, on the Hollinger
  patterns, 5 permutations each: |L| and final-front width of MED, MEDa and AMD, and the share of
  widely shared variables (column count >= 15) in the final fronts.
- `hollinger-periods.txt`: how many periods each model's widely shared variables reach.
- `machine/`: the machine record of each job.

AMD is SuiteSparse AMD 3.3.4, MMD is METIS 5.2.1's, AMDEXA and AMDTRU are the netlib routines, and
MED, MD, MEDa and MDa are the C code of this repository: external and true degree, exact and (a)
approximate.
