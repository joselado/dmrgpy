#!/usr/bin/env bash
# Run docs/figures/<id>/compute.py with the environment pinned.
#
#   bash docs/figures/run.sh <id>
#
# - BLAS/OpenMP threads pinned to 1, PYTHONPATH set to this checkout's src
#   and to docs/figures (for style.py).
# - At most three jobs per machine: a job takes one of three slot locks
#   (flock on docs/figures/.locks/slot{0,1,2}) and waits while all three
#   are taken. Each slot is pinned with taskset to its own physical P-core
#   (CPUS below; on the i5-12600K of D22, CPUs 0-11 are 6 P-cores with 2
#   SMT siblings each, so 0, 2 and 4 are three different cores).
# - Inside a systemd user scope with MemoryMax=8G and no swap, when
#   systemd-run works; otherwise without it, with a note in the log.
# - With FIGURE_QUEUE set to the queue command of a shared machine (called
#   as `queue --mem 8G --cpus 1 --name <text> -- command`), the queue
#   decides when the job starts, pins it and caps its memory, and the slots
#   and the scope above are not used.
# - Writes docs/figures/<id>/compute.log, RUNNING while it runs, and DONE
#   (exit 0 and data.npz written) or FAILED at the end.
# - On success, common.py stamps data.npz with the git commit, the host,
#   the dmrgpy path and the wall time (key "provenance").
#
# Environment: PYTHON (default python3), FIGURE_CPUS (default "0 2 4"),
# FIGURE_QUEUE (default none), FIGURE_MEM (default 8G, used with the queue).
set -u
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
id="${1:?usage: run.sh <id>}"
dir="$here/$id"
[ -f "$dir/compute.py" ] || { echo "no $dir/compute.py" >&2; exit 2; }
PYTHON="${PYTHON:-python3}"
read -r -a CPUS <<< "${FIGURE_CPUS:-0 2 4}"
queue="${FIGURE_QUEUE:-}"
if [ -n "$queue" ] && [ ! -x "$queue" ]; then
    echo "FIGURE_QUEUE=$queue is not an executable" >&2; exit 2
fi

export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$repo/src:$here"

log="$dir/compute.log"
rm -f "$dir/DONE" "$dir/FAILED"
echo "waiting for a slot since $(date '+%F %T')" > "$dir/RUNNING"

# take a free slot; the lock is held by fd 9, inherited by the job, so it
# is released exactly when this script ends
mkdir -p "$here/.locks"
slot=""
[ -n "$queue" ] && slot=queue
while [ -z "$slot" ]; do
    for s in "${!CPUS[@]}"; do
        exec 9>>"$here/.locks/slot$s"
        if flock -n 9; then slot=$s; break; fi
        exec 9>&-
    done
    [ -z "$slot" ] && sleep 20
done
if [ -n "$queue" ]; then cpu="chosen by the queue"; else cpu="${CPUS[$slot]}"; fi
trap 'rm -f "$dir/RUNNING"' EXIT
echo "slot $slot cpu $cpu host $(hostname) pid $$ since $(date '+%F %T')" > "$dir/RUNNING"

if [ -n "$queue" ]; then
    cmd=("$queue" --mem "${FIGURE_MEM:-8G}" --cpus 1 --name "figure $id" -- "$PYTHON" -u compute.py)
else
    cmd=(taskset -c "$cpu" "$PYTHON" -u compute.py)
fi
scope=(systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0)
{
    echo "# $id on $(hostname), slot $slot, cpu $cpu, $(date '+%F %T')"
    echo "# PYTHON=$PYTHON PYTHONPATH=$PYTHONPATH"
} > "$log"
if [ -n "$queue" ]; then
    echo "# memory cap: ${FIGURE_MEM:-8G}, by $queue" >> "$log"
elif command -v systemd-run > /dev/null && "${scope[@]}" true 2> /dev/null; then
    cmd=("${scope[@]}" "${cmd[@]}")
    echo "# memory cap: systemd scope, MemoryMax=8G, MemorySwapMax=0" >> "$log"
else
    echo "# memory cap: none (systemd-run --user not available)" >> "$log"
fi

cd "$dir"
start=$(date +%s)
"${cmd[@]}" >> "$log" 2>&1
status=$?
seconds=$(( $(date +%s) - start ))
if [ -n "$queue" ]; then
    # the queue reports the time of the job without the wait before it
    ran=$(sed -n 's/^# .*job [0-9]* exit [0-9]* after \([0-9]*\) s.*/\1/p' "$log" | tail -1)
    seconds=${ran:-$seconds}
fi
echo "# exit $status after $seconds s" >> "$log"
if [ $status -eq 0 ] && [ -f "$dir/data.npz" ] && [ "$dir/data.npz" -nt "$dir/RUNNING" ]; then
    "$PYTHON" "$here/common.py" "$dir/data.npz" "$seconds" >> "$log" 2>&1
    date '+%F %T' > "$dir/DONE"
else
    echo "exit $status $(date '+%F %T')" > "$dir/FAILED"
fi
exit $status
