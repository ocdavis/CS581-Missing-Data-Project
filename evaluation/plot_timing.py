#!/usr/bin/env python3
"""Runtime and peak memory of TOB-QMC and ECToBlob per condition.

Reads the CSV files written by benchmark/run_timing.sbatch (one row per
run) and draws two panels of box plots, one group per condition and one box
per method: wall-clock time in minutes and peak memory (maximum resident set
size) in MB. The mean and standard deviation per method and condition are
printed as well.

    python3 evaluation/plot_timing.py results/tob-qmc_timing.csv \\
        results/ectoblob_timing.csv --output results/runtime_memory.jpg

Runs with a non-zero exit status are left out and reported. Needs matplotlib.
"""

from __future__ import annotations

import argparse
import csv
import statistics
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from plot_errors import GRID, INK, MUTED, condition_key, condition_label

# method column of the timing CSV -> (label, colour), as in the other figures
METHODS = {"tob-qmc": ("TOB-QMC", "#2a78d6"),
           "ectoblob": ("ECToBlob", "#eb6834")}
PANELS = [("wall_s", 1 / 60, "Runtime (minutes)"),
          ("max_rss_mb", 1, "Peak memory (MB)")]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("csv", nargs="+", type=Path,
                        help="CSV file(s) written by run_timing.sbatch")
    parser.add_argument("--output", type=Path,
                        default=Path("runtime_memory.jpg"))
    args = parser.parse_args()

    # values[column][method][condition] -> one value per run
    values = {col: defaultdict(lambda: defaultdict(list)) for col, _, _ in PANELS}
    failed = 0
    for path in args.csv:
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                if row["exit_status"] != "0":
                    failed += 1
                    continue
                for col, scale, _ in PANELS:
                    values[col][row["method"]][row["condition"]].append(
                        float(row[col]) * scale)
    if failed:
        print(f"left out {failed} run(s) with a non-zero exit status")
    methods = [m for m in METHODS if m in values["wall_s"]]
    methods += [m for m in values["wall_s"] if m not in METHODS]
    if not methods:
        raise SystemExit("no rows to plot")
    conditions = sorted({c for m in methods for c in values["wall_s"][m]},
                        key=condition_key)
    labels = [condition_label(c, 500, False) for c in conditions]
    labels = [lab + "\ncomplete" if "missing" not in lab else lab
              for lab in labels]

    print(f"{'condition':28s} {'method':9s} {'runs':>4s} "
          f"{'minutes':>14s} {'peak MB':>12s}")
    for cond in conditions:
        for m in methods:
            t, mem = values["wall_s"][m][cond], values["max_rss_mb"][m][cond]
            if t:
                sd = statistics.stdev(t) if len(t) > 1 else 0.0
                print(f"{cond:28s} {m:9s} {len(t):4d} "
                      f"{statistics.mean(t):6.1f} (sd {sd:3.1f}) "
                      f"{statistics.mean(mem):12.0f}")

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 12,
                         "axes.edgecolor": MUTED, "text.color": INK,
                         "axes.labelcolor": MUTED, "xtick.color": MUTED,
                         "ytick.color": MUTED})
    fig, axes = plt.subplots(1, 2, figsize=(15, 4.6))
    step = 0.8 / len(methods)
    for ax, (col, _, ylabel) in zip(axes, PANELS):
        for k, m in enumerate(methods):
            label, colour = METHODS.get(m, (m, "#a3a29b"))
            xs, data = [], []
            for i, cond in enumerate(conditions):
                vals = values[col][m].get(cond)
                if vals:
                    xs.append(i - 0.4 + (k + 0.5) * step)
                    data.append(vals)
            box = ax.boxplot(
                data, positions=xs, widths=step * 0.8, patch_artist=True,
                manage_ticks=False,
                boxprops={"facecolor": colour, "edgecolor": INK, "linewidth": 0.8},
                medianprops={"color": INK, "linewidth": 1.4},
                whiskerprops={"color": INK, "linewidth": 0.8},
                capprops={"color": INK, "linewidth": 0.8},
                flierprops={"marker": "o", "markersize": 3,
                            "markerfacecolor": colour,
                            "markeredgecolor": INK, "markeredgewidth": 0.4})
            box["boxes"][0].set_label(label)
        ax.set_ylabel(ylabel)
        ax.set_xticks(range(len(conditions)), labels, fontsize=10)
        ax.set_ylim(bottom=0)
        ax.yaxis.grid(True, color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(length=0)
    fig.legend(*axes[0].get_legend_handles_labels(), ncols=len(methods),
               loc="upper right", frameon=False, handlelength=1.2)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=200, facecolor="white")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
