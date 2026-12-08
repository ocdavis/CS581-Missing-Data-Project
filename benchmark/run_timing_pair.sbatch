#!/usr/bin/env bash
# Time TOB-QMC and ECToBlob side by side on one node that nobody else can use.
#
#   sbatch benchmark/run_timing_pair.sbatch [condition ...]
#
# Runs of benchmark/run_timing.sbatch are slowed down a lot by other jobs on
# the same node (TOB-QMC by about 50% next to five other jobs), so this job
# takes the whole node (--exclusive) and runs the two methods at the same
# time, each kept on the cores of its own processor (socket): TOB-QMC on the
# first, ECToBlob on the second. Each method always has exactly the other one
# as its neighbour, which slowed both by only 2 to 6% in a test.
#
# The replicates are done in passes, every condition in each pass, so that a
# complete result for the first replicates exists before the job is finished.
# Everything else (settings, output files, CSV columns) is as in
# run_timing.sbatch, which does the actual runs.
#
# Settings (environment variables, set before sbatch):
#   PASSES   replicates of each pass, passes separated by ";"
#            (default: "00 .. 09;10 .. 19")
#   OUT      output directory (default: timing_solo)
#   INPUT, TREE_QMC_BUILD, RSCRIPT   as in run_timing.sbatch
#SBATCH --time=24:00:00
#SBATCH --job-name=timing
#SBATCH --partition=cs
#SBATCH --account=cs-melkebir
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --mem=32g
#SBATCH --output=logs/timing_pair_%j_log.txt

set -u
if [ "$#" -gt 0 ]; then
    CONDITIONS=("$@")
else
    CONDITIONS=(miss_0_len_500 miss_0_len_25_files_100 miss_50_len_500_files_80
                miss_80_len_500_files_80 miss_80_len_500_files_99)
fi
PASSES=${PASSES:-00 01 02 03 04 05 06 07 08 09;10 11 12 13 14 15 16 17 18 19}
export OUT=${OUT:-timing_solo}

cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs "$OUT"
job=${SLURM_JOB_ID:-local}

# the cores of each socket, e.g. 0-15 and 16-31
socket_cpus() {
    lscpu -p=CPU,SOCKET | awk -F, -v s="$1" \
        '!/^#/ && $2 == s { printf "%s%s", sep, $1; sep = "," }'
}
cpus0=$(socket_cpus 0)
cpus1=$(socket_cpus 1)
if [ -z "$cpus0" ] || [ -z "$cpus1" ]; then
    echo "this node does not have two sockets" >&2
    exit 1
fi
echo "=== $(hostname -s): tob-qmc on cores $cpus0, ectoblob on cores $cpus1 ==="
echo "=== conditions: ${CONDITIONS[*]} ==="
echo "=== passes: $PASSES ==="

stream() {    # stream <method> <cores>
    local IFS=';' pass
    for pass in $PASSES; do
        REPS=$pass taskset -c "$2" bash benchmark/run_timing.sbatch "$1" "${CONDITIONS[@]}"
    done
}
stream tob-qmc "$cpus0" > "logs/timing_pair_${job}_tob-qmc.txt" 2>&1 &
stream ectoblob "$cpus1" > "logs/timing_pair_${job}_ectoblob.txt" 2>&1 &
wait
echo "=== done; results in $OUT ==="
