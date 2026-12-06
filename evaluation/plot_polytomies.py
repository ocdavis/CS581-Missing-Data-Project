#!/usr/bin/env python3
"""Polytomies of the estimated trees of blobs next to the true ones.

One row per experiment (the same rows as plot_overview.py). Left: mean
number of polytomies per tree as bars with 95% confidence intervals, and the
median as a circle. Right: box plots of the largest polytomy degree (3 = no
polytomy), with the median as a line and the mean as a diamond. The true trees of
blobs are drawn as their own series. Reads the CSV files written by
polytomy_stats.py:

    python3 evaluation/plot_polytomies.py results/tob_qmc_polytomies.csv \\
        results/ectoblob_polytomies.csv --output results/polytomies.jpg

With ``--separate``, one figure per experiment is written as well, named
after the output file: polytomies_truncated.jpg, polytomies_missing.jpg,
polytomies_partial_missing.jpg and polytomies_partial_missing_80.jpg.
``--letters`` prefixes the row titles with (a), (b), ... in the same order
as plot_overview.py, and ``--hide-sup`` drops the figure's super title.

Needs matplotlib.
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

from plot_errors import GRID, INK, METHODS, MUTED, excluded, method_label
from plot_overview import ROWS

TRUE = ("True tree of blobs", "#52514e")
# file name suffix of each row of ROWS, matching the fn_fp_*.jpg figures
SUFFIXES = ["truncated", "missing", "partial_missing", "partial_missing_80"]


def mean_ci(values: list[float]) -> tuple[float, float]:
    n = len(values)
    mean = sum(values) / n
    if n < 2:
        return mean, 0.0
    var = sum((v - mean) ** 2 for v in values) / (n - 1)
    return mean, 1.96 * (var / n) ** 0.5


def draw(rows: list, values: dict, series: list, output: Path,
         letters: bool = False, hide_sup: bool = False) -> None:
    """Draw the given rows of ROWS (one experiment each) into one figure."""
    single = len(rows) == 1
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 11,
                         "axes.edgecolor": MUTED, "text.color": INK,
                         "axes.labelcolor": MUTED, "xtick.color": MUTED,
                         "ytick.color": MUTED})
    fig, axes = plt.subplots(len(rows), 2, figsize=(15, 4.1 * len(rows) + (0.5 if single else 0)),
                             sharey="col", squeeze=False)
    step = 0.8 / len(series)
    for r, row in enumerate(rows):
        title, xlabel, conditions = row
        for c, stat in enumerate(("polytomies", "max_degree")):
            ax = axes[r][c]
            for k, (label, colour) in enumerate(series):
                xs, data = [], []
                for i, (cond, _) in enumerate(conditions):
                    vals = list(values[stat][label].get(cond, {}).values())
                    if vals:
                        xs.append(i - 0.4 + (k + 0.5) * step)
                        data.append(vals)
                if not xs:
                    continue
                if stat == "polytomies":
                    means, cis = zip(*(mean_ci(v) for v in data))
                    ax.bar(xs, means, width=step * 0.9, color=colour,
                           label=label, yerr=cis, capsize=2,
                           error_kw={"ecolor": INK, "elinewidth": 0.8})
                    ax.plot(xs, [statistics.median(v) for v in data], "o",
                            color="white", markeredgecolor=INK,
                            markeredgewidth=1.0, markersize=6, zorder=3)
                else:
                    box = ax.boxplot(
                        data, positions=xs, widths=step * 0.8,
                        patch_artist=True, manage_ticks=False,
                        showmeans=True,
                        meanprops={"marker": "D", "markersize": 5,
                                   "markerfacecolor": "white",
                                   "markeredgecolor": INK,
                                   "markeredgewidth": 1.0},
                        boxprops={"facecolor": colour, "edgecolor": INK,
                                  "linewidth": 0.8},
                        medianprops={"color": "white" if label == TRUE[0]
                                     else INK, "linewidth": 1.4},
                        whiskerprops={"color": INK, "linewidth": 0.8},
                        capprops={"color": INK, "linewidth": 0.8},
                        flierprops={"marker": "o", "markersize": 3,
                                    "markerfacecolor": colour,
                                    "markeredgecolor": INK,
                                    "markeredgewidth": 0.4})
                    box["boxes"][0].set_label(label)
            ax.set_xticks(range(len(conditions)), [t for _, t in conditions])
            ax.set_xlabel(xlabel)
            ax.set_ylabel("Polytomies per tree\n(bar: mean, circle: median)"
                          if stat == "polytomies" else
                          "Largest polytomy degree\n(line: median, diamond: mean)")
            ax.tick_params(labelleft=True, length=0)
            ax.yaxis.grid(True, color=GRID, linewidth=0.8)
            ax.set_axisbelow(True)
            ax.spines[["top", "right", "left"]].set_visible(False)
        if not single:
            heading = title
            if letters:
                heading = f"({chr(ord('a') + ROWS.index(row))}) {title}"
            axes[r][0].set_title(heading, loc="left", fontsize=13, color=INK,
                                 fontweight="bold", pad=10)
    axes[0][0].set_ylim(bottom=0)
    axes[0][1].set_ylim(bottom=0)

    handles, labels = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, labels, ncols=len(series), loc="upper right",
               frameon=False, handlelength=1.2, fontsize=12)
    if not single and not hide_sup:
        fig.suptitle("Polytomies of the estimated and true trees of blobs, "
                     "CAMUS n50", x=0.01, ha="left", fontsize=15, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.9 if single else 0.97), h_pad=2.0)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=150, facecolor="white")
    plt.close(fig)
    print(f"wrote {output}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("csv", nargs="+", type=Path,
                        help="CSV file(s) written by polytomy_stats.py")
    parser.add_argument("--output", type=Path, default=Path("polytomies.jpg"))
    parser.add_argument("--exclude", nargs="+", default=[], metavar="PATTERN",
                        help="leave out methods whose file name matches, "
                             "e.g. --exclude \"*astral*\"")
    parser.add_argument("--separate", action="store_true",
                        help="also write one figure per experiment")
    parser.add_argument("--letters", action="store_true",
                        help="prefix the row titles with (a), (b), ...")
    parser.add_argument("--hide-sup", action="store_true",
                        help="hides the super title")
    args = parser.parse_args()

    # values[statistic][series label][condition] -> one value per replicate
    values = {s: defaultdict(lambda: defaultdict(dict))
              for s in ("polytomies", "max_degree")}
    for path in args.csv:
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                label = method_label(row["method"])
                if not label or excluded(row["method"], args.exclude):
                    continue
                cond, rep = row["condition"], row["replicate"]
                for s in values:
                    values[s][label][cond][rep] = float(row[f"est_{s}"])
                    values[s][TRUE[0]][cond][rep] = float(row[f"ref_{s}"])
    series = [TRUE] + [(lab, colour) for _, lab, colour in METHODS
                       if lab in values["polytomies"]]

    draw(ROWS, values, series, args.output, args.letters, args.hide_sup)
    if args.separate:
        for row, suffix in zip(ROWS, SUFFIXES):
            draw([row], values, series, args.output.with_name(
                f"{args.output.stem}_{suffix}{args.output.suffix}"),
                args.letters, args.hide_sup)


if __name__ == "__main__":
    main()
