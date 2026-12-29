#!/bin/sh
# Record the machine, compilers and code revisions of a run: machine.sh "CC CFLAGS" JULIA
echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "host: $(hostname)"
echo "job: ${SLURM_JOB_ID:-none} ${SLURM_ARRAY_TASK_ID:-} partition ${SLURM_JOB_PARTITION:-none}"
echo "revision: $(git rev-parse HEAD 2>/dev/null)"
echo "CC: $1"; ${1%% *} --version 2>&1 | head -1; gfortran --version 2>&1 | head -1
$2 --version 2>&1
echo; lscpu 2>/dev/null; echo; free -g 2>/dev/null
