#!/bin/bash
# One matrix per array task: sbatch --array=LIST [resources] slurm/chunk.sbatch SET [METHOD]
# runs make chunk-SET-N (or chunk-SET-N-METHOD) for N the array index. Submitted by submit.sh.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=md-%x-%a-%j.log
module load gcc/14.2.0 julia/1.12.6
# the julia module also loads libcurl/7.49.1, which breaks https for git and curl; Julia has its own
module unload libcurl
export CC=${CC:-gcc}
cd "$SLURM_SUBMIT_DIR"
make "chunk-$1-$SLURM_ARRAY_TASK_ID${2:+-$2}"
