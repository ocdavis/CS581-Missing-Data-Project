#!/usr/bin/env bash
# Time and measure the peak memory of TOB-QMC or ECToBlob, one replicate at a
# time on one core, so the two methods can be compared.
#
#   sbatch benchmark/run_timing.sbatch tob-qmc  [condition ...]
#   sbatch benchmark/run_timing.sbatch ectoblob [condition ...]
#
# Both methods are run by this one script so that everything except the
# method itself is the same: one core, one run at a time, the same gene trees
# (iqtree_500.nwk), the same TREE-QMC base tree, the same replicates, and the
# same measurement (/usr/bin/time -v around the whole method). What is timed
# is the step from gene trees + base tree to the tree of blobs:
#
#   tob-qmc   p-value search around every branch (exhaustive) followed by the
#             contraction, as in tob_qmc/run_tob_qmc.sbatch
#   ectoblob  Rscript ectoblob/ectoblob.R with the settings of
#             ectoblob/ectoblob_config.toml
#
# Gene tree estimation and the base tree are not included. Nothing under
# data/gene_trees is changed: trees, logs and the /usr/bin/time report of
# each run go to timing/<method>/<condition>/<replicate>/, and one line per
# run is added to timing/<method>_timing.csv:
#
#   method,condition,replicate,wall_s,user_s,sys_s,max_rss_mb,exit_status,
#   same_as_existing,host,cpu_model
#
# same_as_existing says whether the tree is identical to the one already in
# the replicate folder (yes / no / - if there is none), as a check that the
# timed run is the run the accuracy results came from. A run whose time
# report already exists is skipped; delete its folder to repeat it.
#
# To be comparable, both people should use the SAME node: the first one to
# run looks up the node in the log or CSV (host column) and the other adds
# --nodelist=<that node> to sbatch. For example
#   sbatch --nodelist=ccc0123 benchmark/run_timing.sbatch tob-qmc miss_0_len_500
#
# Settings (environment variables, set before sbatch):
#   REPS             replicates to run (default: "00 01 02 03 04 05 06 07 08 09")
#   INPUT            gene tree directory (default: data/gene_trees)
#   OUT              output directory (default: timing)
#   TREE_QMC_BUILD   folder holding tree-qmc built with tree-of-blobs support
#                    (default: ../TREE-QMC-tob/build)
#   RSCRIPT          R with MSCquartets, for ectoblob (default: Rscript on PATH)
#SBATCH --time=04:00:00
#SBATCH --job-name=timing
#SBATCH --partition=cs,secondary
#SBATCH --account=cs-melkebir
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16g
#SBATCH --output=logs/timing_%j_log.txt

set -u
METHOD=${1:-}
case "$METHOD" in
    tob-qmc|ectoblob) shift ;;
    *) echo "usage: run_timing.sbatch tob-qmc|ectoblob [condition ...]" >&2; exit 1 ;;
esac
if [ "$#" -gt 0 ]; then
    CONDITIONS=("$@")
else
    # complete data, shortest sequences, and missing taxa in most genes
    CONDITIONS=(miss_0_len_500 miss_0_len_25_files_100 miss_50_len_500_files_80)
fi
REPS=${REPS:-00 01 02 03 04 05 06 07 08 09}
INPUT=${INPUT:-data/gene_trees}
OUT=${OUT:-timing}
RSCRIPT=${RSCRIPT:-Rscript}

# the same for both methods
GENES_NAME=iqtree_500.nwk
# method settings, as used for the accuracy results
TOB_BASE=tree-qmc.nwk        TOB_ALPHA=1e-7  TOB_BETA=0.95
EC_BASE=tree-qmc.brlen.nwk   EC_ALPHA=0.05   EC_BETA=0.8
EC_QTYPE=mul  EC_CORRECTION=Bon  EC_INDEX=early  EC_OUTGROUP=OUT

cd "${SLURM_SUBMIT_DIR:-$PWD}"
# one thread for anything that would otherwise use more
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

[ -x /usr/bin/time ] || { echo "/usr/bin/time not found" >&2; exit 1; }
if [ "$METHOD" = tob-qmc ]; then
    export PATH="${TREE_QMC_BUILD:-$PWD/../TREE-QMC-tob/build}:$PATH"
    command -v tree-qmc > /dev/null || { echo "tree-qmc not found on PATH" >&2; exit 1; }
    tool=$(command -v tree-qmc)
else
    command -v "$RSCRIPT" > /dev/null || { echo "$RSCRIPT not found" >&2; exit 1; }
    tool="$(command -v "$RSCRIPT") ($("$RSCRIPT" -e 'cat(R.version.string, "MSCquartets", as.character(packageVersion("MSCquartets")))' 2>&1 | tail -n 1))"
fi

host=$(hostname -s)
cpu=$(lscpu 2> /dev/null | sed -n 's/^Model name: *//p' | head -n 1 | tr ',' ' ')
mkdir -p "$OUT"
csv=$OUT/${METHOD}_timing.csv
[ -s "$csv" ] || echo "method,condition,replicate,wall_s,user_s,sys_s,max_rss_mb,exit_status,same_as_existing,host,cpu_model" > "$csv"

echo "=== timing $METHOD on $host ($cpu), ${SLURM_CPUS_PER_TASK:-?} core(s), $tool ==="
echo "=== conditions: ${CONDITIONS[*]}; replicates: $REPS ==="

for cond in "${CONDITIONS[@]}"; do
    for rep in $REPS; do
        src=$INPUT/$cond/$rep
        dir=$OUT/$METHOD/$cond/$rep
        genes=$src/$GENES_NAME
        if [ -s "$dir/time.txt" ]; then
            echo "skip   $cond/$rep"
            continue
        fi
        mkdir -p "$dir"
        if [ "$METHOD" = tob-qmc ]; then
            base=$src/$TOB_BASE result=$dir/tob-qmc.nwk existing=$src/tob-qmc.nwk
        else
            base=$src/$EC_BASE result=$dir/ectoblob.tre existing=$src/iqtree_500.ectoblob.tre
        fi
        if [ ! -s "$genes" ] || [ ! -s "$base" ]; then
            echo "FAILED $cond/$rep: missing $genes or $base"
            continue
        fi
        if [ "$METHOD" = tob-qmc ]; then
            # both steps inside one /usr/bin/time: the times add up and the
            # peak memory is the larger of the two
            # shellcheck disable=SC2016
            /usr/bin/time -v -o "$dir/time.tmp" bash -c '
                tree-qmc --blobsearchonly "$1" --store_pvalue --iter_limit_blob 0 \
                    -i "$2" -o "$3/pvalues.nwk" --override > "$3/search.log" 2>&1 &&
                tree-qmc --alpha "$4" --beta "$5" --load_pvalue \
                    -i "$3/pvalues.nwk" -o "$3/tob-qmc.nwk" --override > "$3/contract.log" 2>&1
            ' _ "$base" "$genes" "$dir" "$TOB_ALPHA" "$TOB_BETA"
        else
            /usr/bin/time -v -o "$dir/time.tmp" "$RSCRIPT" ectoblob/ectoblob.R \
                --genes "$genes" --tree "$base" --out "$result" \
                --alpha "$EC_ALPHA" --beta "$EC_BETA" --qtype "$EC_QTYPE" \
                --correction "$EC_CORRECTION" --index "$EC_INDEX" \
                --outgroup "$EC_OUTGROUP" > "$dir/run.log" 2>&1
        fi
        mv "$dir/time.tmp" "$dir/time.txt"

        same=-
        if [ -s "$existing" ] && [ -s "$result" ]; then
            if cmp -s "$existing" "$result"; then same=yes; else same=no; fi
        fi
        row=$(awk -v OFS=, '
            /Elapsed \(wall clock\)/ { n = split($NF, t, ":"); wall = 0
                                       for (i = 1; i <= n; i++) wall = wall * 60 + t[i] }
            /User time \(seconds\)/   { user = $NF }
            /System time \(seconds\)/ { sys = $NF }
            /Maximum resident set size/ { rss = $NF / 1024 }
            /Exit status/             { status = $NF }
            END { printf "%.2f,%.2f,%.2f,%.1f,%s", wall, user, sys, rss, status }
        ' "$dir/time.txt")
        [ -s "$result" ] || echo "FAILED $cond/$rep: no tree written (see $dir)"
        echo "$METHOD,$cond,$rep,$row,$same,$host,$cpu" >> "$csv"
        echo "done   $cond/$rep  $row  same_as_existing=$same"
    done
done
echo "=== results in $csv ==="
