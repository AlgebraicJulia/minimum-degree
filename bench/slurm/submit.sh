#!/bin/sh
# Submit the benchmarks as jobs, one matrix each, from bench/, after (on a login
# node, with module load gcc/14.2.0 julia/1.12.6, module unload libcurl and export CC=gcc, as the
# jobs do)
#   make build         # all codes, 64-bit, and the Julia packages
#   make test
#   make data          # the first test set
#   make data-large    # the second (downloads only; each job converts its matrix on first use)
# If the matrices are not in data, export SSMC_DATA before submitting (sbatch passes the
# environment on). Then, when every job has finished:
#   make merge         # assemble results/small.jsonl and large.jsonl
#   make tables
#
#   sh slurm/submit.sh small|large|slow|hollinger
# small: the six codes on each matrix of the first set; hollinger: AMD, MED, MD, MEDa and MMD on each
# matrix of the third set (the g7jac matrices); large: AMD, MED and MD on each matrix of
# the second set that is on disk (the others are listed, and can be submitted later the same way);
# slow: AMDEXA, AMDTRU and MMD on the same matrices, one job per code and matrix, with the time
# limit SLOW_TIME (default 4 days).
#
# Timings are compared across jobs, so all of them should run on the same kind of node: set
# PARTITION (and CONSTRAINT, if the partition mixes processors). EXCLUSIVE=1 keeps other jobs off
# the node, which gives steadier times but may wait longer.
set -e
WHAT=${1:?usage: submit.sh small|large|slow|hollinger}
OPT="${PARTITION:+--partition=$PARTITION} ${CONSTRAINT:+--constraint=$CONSTRAINT}"
[ "${EXCLUSIVE:-0}" = 1 ] && OPT="$OPT --exclusive"
C=slurm/chunk.sbatch

if [ "$WHAT" = small ]; then
  N=$(grep -v '^#' jl/small.txt | grep -c .)
  sbatch $OPT --job-name=md-small --array=1-$N --time=02:00:00 --mem=16gb $C small
  exit 0
fi
if [ "$WHAT" = hollinger ]; then
  N=$(grep -v '^#' jl/hollinger.txt | grep -c .)
  sbatch $OPT --job-name=md-hollinger --array=1-$N --time=04:00:00 --mem=32gb $C hollinger
  exit 0
fi

# the second set: matrices 1-10 of jl/large.txt have up to 3.5e8 entries, 11-14 from 5e8 to
# 7.7e8; a matrix is on disk once its download (or its binary graph) is complete
DATA=${SSMC_DATA:-data}
LOW=""; HIGH=""; MISSING=""; i=0
for name in $(grep -v '^#' jl/large.txt | cut -f1); do
  i=$((i + 1)); g=${name%/*}; b=${name#*/}; found=0
  for f in $b.bin $b.tar.gz $b.coo.gz $b.tar.bz2 $b.coo.bz2 $b/$b.mtx; do [ -f "$DATA/$g/$f" ] && found=1; done
  if [ $found = 0 ]; then MISSING="$MISSING $i:$name"
  elif [ $i -le 10 ]; then LOW="$LOW,$i"
  else HIGH="$HIGH,$i"; fi
done
if [ "$WHAT" = slow ]; then
  T=${SLOW_TIME:-4-00:00:00}
  for m in AMDEXA AMDTRU MMD; do
    [ -n "$LOW" ] && sbatch $OPT --job-name=md-$m --array=${LOW#,} --time=$T --mem=64gb $C large $m
    [ -n "$HIGH" ] && sbatch $OPT --job-name=md-$m --array=${HIGH#,} --time=$T --mem=160gb $C large $m
  done
elif [ "$WHAT" = large ]; then
  [ -n "$LOW" ] && sbatch $OPT --job-name=md-large --array=${LOW#,} --time=01:30:00 --mem=64gb $C large
  [ -n "$HIGH" ] && sbatch $OPT --job-name=md-large --array=${HIGH#,} --time=02:30:00 --mem=160gb $C large
else
  echo "usage: submit.sh small|large|slow|hollinger"; exit 1
fi
if [ -n "$MISSING" ]; then echo "not on disk, so not submitted:$MISSING"; fi
