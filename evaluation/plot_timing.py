#!/usr/bin/env python3
"""Runtime and peak memory of TOB-QMC and ECToBlob per condition.

Reads the CSV files written by benchmark/run_timing.sbatch (one row per
run) and draws box plots, one box per method and condition: wall-clock time
in minutes in the top row and peak memory (maximum resident set size) in MB
in the bottom row. There is one column of panels per experiment (the rows of
plot_overview.py), showing the conditions of it that were timed; experiments
with fewer than two timed conditions are left out. The mean and standard
deviation per method and condition are printed as well.

    python3 evaluation/plot_timing.py results/tob-qmc_timing.csv \
        results/ectoblob_timing.csv --output results/runtime_memory.jpg

Runs with a non-zero exit status are left out and reported. Needs matplotlib.
"""

from __future__ import annotations

import argparse
import csv
import statistics
import textwrap
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from plot_errors import GRID, INK, MUTED, condition_key, fit_legend
from plot_overview import ROWS

# method column of the timing CSV -> (label, colour), as in the other figures
METHODS = {"tob-qmc": ("TOB-QMC (TREE-QMC)", "#2a78d6"),
           "ectoblob": ("ECToBlob (TREE-QMC)", "#eb6834")}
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
    # one column of panels per experiment with at least two timed conditions
    groups = []
    for title, xlabel, conds in ROWS:
        timed = [(c, tick) for c, tick in conds if c in conditions]
        if len(timed) >= 2:
            groups.append((title, xlabel, timed))
    shown = {c for _, _, timed in groups for c, _ in timed}
    for cond in conditions:
        if cond not in shown:
            print(f"not drawn: {cond}")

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
    fig, axes = plt.subplots(
        2, len(groups), figsize=(1.3 * sum(len(g[2]) for g in groups) + 2.5, 7.6),
        sharey="row", sharex="col", squeeze=False,
        gridspec_kw={"width_ratios": [len(g[2]) for g in groups]})
    step = 0.8 / len(methods)
    for r, (col, _, ylabel) in enumerate(PANELS):
        for g, (title, xlabel, timed) in enumerate(groups):
            ax = axes[r][g]
            for k, m in enumerate(methods):
                label, colour = METHODS.get(m, (m, "#a3a29b"))
                xs, data = [], []
                for i, (cond, _) in enumerate(timed):
                    vals = values[col][m].get(cond)
                    if vals:
                        xs.append(i - 0.4 + (k + 0.5) * step)
                        data.append(vals)
                box = ax.boxplot(
                    data, positions=xs, widths=step * 0.8, patch_artist=True,
                    manage_ticks=False,
                    boxprops={"facecolor": colour, "edgecolor": INK,
                              "linewidth": 0.8},
                    medianprops={"color": INK, "linewidth": 1.4},
                    showmeans=True,
                    meanprops={"marker": "D", "markersize": 4,
                               "markerfacecolor": "white",
                               "markeredgecolor": INK,
                               "markeredgewidth": 0.8},
                    whiskerprops={"color": INK, "linewidth": 0.8},
                    capprops={"color": INK, "linewidth": 0.8},
                    flierprops={"marker": "o", "markersize": 3,
                                "markerfacecolor": colour,
                                "markeredgecolor": INK,
                                "markeredgewidth": 0.4})
                box["boxes"][0].set_label(label)
            ax.set_xticks(range(len(timed)), [tick for _, tick in timed])
            ax.set_xlim(-0.6, len(timed) - 0.4)
            if r == 0:
                # long titles are wrapped so they stay inside their panel
                ax.set_title("\n".join(textwrap.wrap(title, 26)), loc="left", fontsize=12, color=INK,
                             fontweight="bold", pad=10)
            else:
                ax.set_xlabel(xlabel)
            if g == 0:
                ax.set_ylabel(ylabel)
            ax.set_ylim(bottom=0)
            ax.yaxis.grid(True, color=GRID, linewidth=0.8)
            ax.set_axisbelow(True)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.tick_params(length=0)
    top = fit_legend(fig, *axes[0][0].get_legend_handles_labels(), 0.95)
    fig.tight_layout(rect=(0, 0, 1, top), w_pad=2.0)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=200, facecolor="white")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
