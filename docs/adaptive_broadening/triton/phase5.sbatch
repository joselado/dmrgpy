#!/bin/bash -l
# Phase 5 of docs/adaptive_broadening_plan.md at the production sizes:
# one array task per line of groups.txt, each case of the line in its own
# process (phase5.py run), skipped when its npz is already there, so a
# task that ran out of time can be submitted again. The pure-Python NRG
# route needs no compiled extension. Submit from
# $RUN_ROOT (the logs go to
# logs/ there); the commands are in README.txt next to this file.
#SBATCH --job-name=adaptive5
#SBATCH --time=08:00:00
#SBATCH --mem=10G
#SBATCH --cpus-per-task=1
#SBATCH --array=0-8
#SBATCH --output=logs/p5_%A_%a.out

module load scicomp-python-env
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
# Wilson's T_K of the Kondo spin of stm_spectrum (phase5.stm_tk, on D22),
# the unit of its field and exchange
export PHASE5_STM_TK=5.115319590995924e-04
ROOT=${RUN_ROOT:?set RUN_ROOT to the run folder before sbatch}
cd $ROOT/tree
export PYTHONPATH=$ROOT/tree/src
OUT=$ROOT/out
mkdir -p $OUT
cases=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" docs/adaptive_broadening/triton/groups.txt)
echo "task $SLURM_ARRAY_TASK_ID on $(hostname): $cases"
for c in $cases; do
    if [ -f "$OUT/${c//:/_}.npz" ]; then
        echo "$c: done before"
        continue
    fi
    python3 docs/adaptive_broadening/phase5.py run "$c" --out "$OUT"
done
