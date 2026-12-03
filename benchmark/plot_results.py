#!/usr/bin/env python3
"""Plots and Markdown tables of the benchmark's results (the output of run_benchmark.py).

- plots/solved_by_vertex_count.png: games solved within the time limit, by vertex count;
- plots/solved_within_time.png: games solved within each time limit up to the benchmark's (a cactus plot);
- plots/time_by_vertex_count.png: every game's time to solve, or its outcome, by vertex count, one panel per solver;
- plots/mean_time_by_vertex_count.png: the mean time to solve by vertex count, over the solved games only and over all
  games with the unsolved ones at the time limit;
- results/summary.md: the same data as tables, with the runs that did not succeed and the linear programs.
"""

import argparse
import json
import math
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullLocator  # noqa: E402

# Fixed order and colours: the first four slots of a categorical palette checked for colour-vision deficiencies
# (adjacent pairs) and with distinct markers, so that no series is told apart by colour alone.
SOLVERS = [
    ("recursive", "recursive (Zielonka)", "#257de0", "o"),
    ("extremal_prices", "original", "#f47230", "s"),
    ("extremal_prices_paper_opt", "paper_opt", "#00b894", "^"),
    ("extremal_prices_extended", "extended", "#f2a600", "D"),
]
INK, INK_2, GRID, AXIS, SURFACE = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#ffffff"
NOT_SOLVED = ("timeout", "rejected", "undecided", "wrong", "failed")
# Every figure names the solvers, so that it can be read on its own
CAPTION = [
    "recursive: Zielonka's algorithm (ggg's recursive solver). Extremal prices, with --depth 1 --probes 3 "
    "--root-factor 0 (no guarantee):",
    "original: Fijalkow's construction on Theorem 2 of OpenAI's strongly polynomial LP, as written; "
    "paper_opt: with refinements",
    "that the two works imply; extended: with refinements from other work (after Oink) that keep the approach.",
]


def style(ax):
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=INK_2, labelsize=9, length=0)
    ax.grid(axis="y", color=GRID, linewidth=0.8, linestyle="-")
    ax.set_axisbelow(True)


def figure(title, subtitle, notes=(), rows=1, cols=1, height=5.6, top=1.25, left=0.08, right=0.97):
    """A figure with a title, a subtitle, the axes, and at the bottom the notes and the caption naming the solvers;
    top is the space above the axes in inches."""
    width = 8.0
    fig, axes = plt.subplots(rows, cols, figsize=(width, height), dpi=150, sharex=True, sharey=True, squeeze=False)
    fig.patch.set_facecolor(SURFACE)
    lines = list(notes) + CAPTION
    bottom = 0.5 + 0.16 * len(lines)
    fig.subplots_adjust(left=left, right=right, top=1 - top / height, bottom=bottom / height, hspace=0.32, wspace=0.08)
    fig.text(0.08, 1 - 0.22 / height, title, fontsize=12, color=INK, weight="bold", va="top")
    fig.text(0.08, 1 - 0.5 / height, subtitle, fontsize=9, color=INK_2, va="top")
    for i, line in enumerate(lines):
        fig.text(0.08, (0.08 + 0.16 * (len(lines) - 1 - i)) / height, line, fontsize=7.5, color=INK_2, va="bottom")
    for ax in axes.flat:
        style(ax)
    return fig, axes[0][0] if rows == cols == 1 else axes


def marks(name, colour, marker):
    """Marker style: open rings for the reference solver, drawn on top so that they stay visible where another
    solver has the same value; filled markers with a surface ring for the others."""
    if name == "recursive":
        return dict(marker=marker, markersize=10, markerfacecolor="none", markeredgecolor=colour, markeredgewidth=1.5)
    return dict(marker=marker, markersize=6.5, markerfacecolor=colour, markeredgecolor=SURFACE, markeredgewidth=1.2)


def legend(fig, names, suffix=None):
    """The solvers' legend at the top of the figure, under the subtitle; suffix gives text to add to a label."""
    suffix = suffix or {}
    handles = [Line2D([], [], color=colour, linewidth=1.5, label=label + suffix.get(name, ""),
                      **marks(name, colour, marker))
               for name, label, colour, marker in SOLVERS if name in names]
    box = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.075, 1 - 0.72 / fig.get_figheight()),
                     ncol=4, frameon=False, fontsize=9, handlelength=2.2, columnspacing=1.6)
    for text in box.get_texts():
        text.set_color(INK_2)


def solved_by_vertex_count(records, sizes, games, timeout, out):
    fig, ax = figure("Games solved by vertex count: Zielonka's algorithm vs extremal prices",
                     "%s; time limit %g s per game" % (games, timeout),
                     ["A line ends where no game of a vertex count was solved; larger games were not run."])
    names = []
    for name, label, colour, marker in SOLVERS:
        run = [n for n in sizes if any(r["status"] != "skipped" for r in records.get((name, n), []))]
        if not run:
            continue
        solved = [sum(r["status"] == "success" for r in records[(name, n)]) for n in run]
        ax.plot(run, solved, color=colour, linewidth=1.5, zorder=2, clip_on=False)
        ax.plot(run, solved, linestyle="none", clip_on=False, zorder=4 if name == "recursive" else 3,
                **marks(name, colour, marker))
        names.append(name)
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator(sizes))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%d" % v))
    ax.set_xlim(sizes[0] / 1.08, sizes[-1] * 1.08)
    ax.set_ylim(0, max(len(group) for (name, _), group in records.items() if name == "recursive"))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("vertices", color=INK_2, fontsize=9)
    ax.set_ylabel("games solved", color=INK_2, fontsize=9)
    legend(fig, names)
    fig.savefig(out, facecolor=SURFACE)
    plt.close(fig)


def seconds(value):
    if value >= 1:
        return "%.3g s" % value
    if value >= 1e-3:
        return "%.3g ms" % (value * 1e3)
    return "%.3g µs" % (value * 1e6)


def solved_within_time(records, total, games, timeout, out):
    fig, ax = figure("Games solved within a time limit: Zielonka's algorithm vs extremal prices",
                     "%s; a line steps up when one more game is solved" % games)
    lowest = timeout
    names, counts = [], {}
    for name, label, colour, marker in SOLVERS:
        runs = [r for (solver, _), group in records.items() if solver == name for r in group]
        if not runs:
            continue
        times = sorted(r["time"] for r in runs if r["status"] == "success")
        lowest = min([lowest] + times)
        xs, ys = [], []
        for k, t in enumerate(times, 1):
            xs += [t, t]
            ys += [k - 1, k]
        xs.append(timeout)
        ys.append(len(times))
        ax.plot(xs, ys, color=colour, linewidth=1.5, zorder=2, clip_on=False)
        ax.plot([timeout], [len(times)], linestyle="none", clip_on=False, zorder=4 if name == "recursive" else 3,
                **marks(name, colour, marker))
        names.append(name)
        counts[name] = ": %d" % len(times)
    ax.set_xscale("log")
    ax.set_xlim(10 ** (int(f"{lowest:e}".split("e")[1]) - 0.2), timeout)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: seconds(v)))
    ax.set_ylim(0, total)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("time limit per game (time to solve, log scale)", color=INK_2, fontsize=9)
    ax.set_ylabel("games solved", color=INK_2, fontsize=9)
    legend(fig, names, counts)
    fig.savefig(out, facecolor=SURFACE)
    plt.close(fig)


def time_by_vertex_count(records, sizes, games, timeout, out):
    """Small multiples, one panel per solver: every game's time to solve by vertex count (spread within its column,
    in order of time), and the games not solved in a band above the time limit, by outcome."""
    names = [s for s in SOLVERS if any(solver == s[0] for solver, _ in records)]
    rows = (len(names) + 1) // 2
    fig, axes = figure("Time per game by vertex count: Zielonka's algorithm vs extremal prices",
                       "%s; one dot per game; time limit %g s (grey line)" % (games, timeout),
                       rows=rows, cols=2, height=2.2 * rows + 2.3, top=1.25, left=0.12, right=0.97)
    band = timeout * 8
    solved_times = [r["time"] for group in records.values() for r in group if r["status"] == "success"]
    lowest = 10 ** (int(f"{min(solved_times):e}".split("e")[1]))
    outcomes = [("timeout", "o", "none", "timeout"), ("rejected", "x", None, "answer rejected by the check"),
                ("undecided", "P", None, "undecided (price 0)"), ("wrong", "X", None, "wrong"),
                ("failed", "*", None, "failed")]
    shown = set()
    for ax, (name, label, colour, _) in zip(axes.flat, names):
        groups = {n: records.get((name, n), []) for n in sizes}
        total = sum(len(g) for g in groups.values())
        solved = sum(r["status"] == "success" for g in groups.values() for r in g)
        ax.set_title("%s: %d of %d solved" % (label, solved, total), fontsize=9.5, color=INK, loc="left", pad=6)
        ax.axhline(timeout, color=AXIS, linewidth=0.8, zorder=1)
        skipped = []
        for i, n in enumerate(sizes):
            group = groups[n]
            if not group or all(r["status"] == "skipped" for r in group):
                skipped.append(i)
                continue
            done = sorted(r["time"] for r in group if r["status"] == "success")
            others = [r["status"] for r in group if r["status"] in NOT_SOLVED]
            spread = lambda k: [i] if k == 1 else [i - 0.3 + 0.6 * j / (k - 1) for j in range(k)]  # noqa: E731
            if done:
                ax.plot(spread(len(done)), done, linestyle="none", marker="o", markersize=4.2, markerfacecolor=colour,
                        markeredgecolor=SURFACE, markeredgewidth=0.5, zorder=3, clip_on=False)
            order = [o for o, _, _, _ in outcomes]
            others.sort(key=order.index)
            for x, status in zip(spread(len(others)) if others else [], others):
                _, marker, face, _ = outcomes[order.index(status)]
                ax.plot([x], [band], linestyle="none", marker=marker, markersize=4.6,
                        markerfacecolor=colour if face is None else face, markeredgecolor=colour,
                        markeredgewidth=1.0, zorder=3, clip_on=False)
                shown.add(status)
        if skipped:
            ax.text((skipped[0] + skipped[-1]) / 2, band, "not run", fontsize=8, color=INK_2, ha="center",
                    va="center")
        ax.set_yscale("log")
        ax.set_ylim(lowest, band * 2.5)
        ticks = [10.0 ** e for e in range(int(round(math.log10(lowest))), 3) if 10.0 ** e < timeout]
        ax.yaxis.set_major_locator(FixedLocator(ticks + [band]))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "not solved" if v == band else seconds(v)))
        ax.set_xlim(-0.6, len(sizes) - 0.4)
        ax.xaxis.set_major_locator(FixedLocator(range(len(sizes))))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%d" % sizes[int(round(v))]))
    for ax in axes.flat[len(names):]:
        ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("vertices", color=INK_2, fontsize=9)
    for row in axes:
        row[0].set_ylabel("time to solve", color=INK_2, fontsize=9)
    handles = [Line2D([], [], linestyle="none", marker="o", markersize=4.6, markerfacecolor=INK_2,
                      markeredgecolor=SURFACE, label="solved (time to solve)")]
    handles += [Line2D([], [], linestyle="none", marker=marker, markersize=4.6,
                       markerfacecolor=INK_2 if face is None else face, markeredgecolor=INK_2, markeredgewidth=1.0,
                       label=text) for status, marker, face, text in outcomes if status in shown]
    box = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.075, 1 - 0.72 / fig.get_figheight()),
                     ncol=len(handles), frameon=False, fontsize=8.5, handletextpad=0.3, columnspacing=1.4)
    for text in box.get_texts():
        text.set_color(INK_2)
    fig.savefig(out, facecolor=SURFACE)
    plt.close(fig)


def mean_time_by_vertex_count(records, sizes, games, timeout, out):
    """Two panels: the mean time to solve by vertex count over the solved games only (optimistic), and over all games
    with the unsolved ones at the time limit (a lower bound on the mean)."""
    fig, axes = figure("Mean time by vertex count: Zielonka's algorithm vs extremal prices",
                       "%s; time limit %g s per game (grey line)" % (games, timeout), rows=2, cols=1, height=8.6,
                       top=1.3, left=0.11)
    panels = [("Mean over the solved games only (optimistic: it ignores the games not solved)", "solved"),
              ("Mean over all games of a vertex count, unsolved ones counted at the %g s limit (a lower bound)"
               % timeout, "all")]
    solved_times = [r["time"] for group in records.values() for r in group if r["status"] == "success"]
    lowest = int(math.floor(math.log10(min(solved_times))))
    names = []
    for ax, (title, mode) in zip(axes.flat, panels):
        ax.set_title(title, fontsize=9.5, color=INK, loc="left", pad=6)
        for name, _, colour, marker in SOLVERS:
            xs, ys = [], []
            for n in sizes:
                group = records.get((name, n), [])
                if not group or all(r["status"] == "skipped" for r in group):
                    continue
                solved = [r["time"] for r in group if r["status"] == "success"]
                if mode == "solved" and not solved:
                    continue
                times = solved if mode == "solved" else [r["time"] if r["status"] == "success" else timeout
                                                         for r in group]
                xs.append(n)
                ys.append(statistics.mean(times))
            if not xs:
                continue
            ax.plot(xs, ys, color=colour, linewidth=1.5, zorder=2, clip_on=False)
            ax.plot(xs, ys, linestyle="none", clip_on=False, zorder=4 if name == "recursive" else 3,
                    **marks(name, colour, marker))
            if name not in names:
                names.append(name)
        ax.axhline(timeout, color=AXIS, linewidth=0.8, zorder=1)
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator(sizes))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%d" % v))
        ax.set_xlim(sizes[0] / 1.08, sizes[-1] * 1.08)
        ax.set_yscale("log")
        ax.set_ylim(10.0 ** lowest, timeout * 1.5)
        ax.yaxis.set_major_locator(FixedLocator([10.0 ** e for e in range(lowest, 3)]))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: seconds(v)))
        ax.tick_params(labelbottom=True)
        ax.set_ylabel("mean time to solve", color=INK_2, fontsize=9)
    axes.flat[-1].set_xlabel("vertices", color=INK_2, fontsize=9)
    legend(fig, names)
    fig.savefig(out, facecolor=SURFACE)
    plt.close(fig)


def summary(records, sizes, games_per_size, timeout):
    labels = {name: label for name, label, _, _ in SOLVERS}
    names = [name for name, _, _, _ in SOLVERS if any(solver == name for solver, _ in records)]
    lines = ["Games solved of %s per vertex count, with the median time to solve of the solved games; time limit %g s."
             % (games_per_size, timeout), "A dash: not run, since no game of a smaller vertex count was solved.", "",
             "| vertices | " + " | ".join(labels[n] for n in names) + " |",
             "|---:|" + "---|" * len(names)]
    for n in sizes:
        cells = []
        for name in names:
            group = records.get((name, n), [])
            if not group or all(r["status"] == "skipped" for r in group):
                cells.append("-")
                continue
            times = [r["time"] for r in group if r["status"] == "success"]
            cell = "%d" % len(times) + (" (%s)" % seconds(statistics.median(times)) if times else "")
            others = ", ".join("%d %s" % (sum(r["status"] == s for r in group), s)
                               for s in ("rejected", "undecided", "wrong", "failed")
                               if any(r["status"] == s for r in group))
            cells.append(cell + ("; " + others if others else ""))
        lines.append("| %d | " % n + " | ".join(cells) + " |")
    lines += ["", "| solver | solved | timeout | rejected | undecided | wrong | failed | not run "
              "| solved without linear programs | linear programs' share of the solved games' time |",
              "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for name in names:
        runs = [r for (solver, _), group in records.items() if solver == name for r in group]
        count = {s: sum(r["status"] == s for r in runs) for s in NOT_SOLVED + ("success", "skipped")}
        solved = [r for r in runs if r["status"] == "success"]
        if name == "recursive":
            no_lp = share = "n/a"
        else:
            no_lp = "%d" % sum(r["statistics"].get("lp_solves", 0) == 0 for r in solved)
            lp = sum(r["statistics"].get("time_lp", 0) for r in solved)
            rest = sum(r["statistics"].get("time_algorithm", 0) for r in solved)
            share = "%.0f%%" % (100 * lp / (lp + rest)) if lp + rest > 0 else "n/a"
        lines.append("| %s | %d | %d | %d | %d | %d | %d | %d | %s | %s |" % (
            labels[name], count["success"], count["timeout"], count["rejected"], count["undecided"], count["wrong"],
            count["failed"], count["skipped"], no_lp, share))
    return "\n".join(lines) + "\n"


def main():
    here = Path(__file__).parent
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("results", nargs="?", default=str(here / "results" / "results.json"))
    parser.add_argument("--plots", default=str(here / "plots"), help="directory of the PNG plots")
    parser.add_argument("--summary", default=str(here / "results" / "summary.md"), help="Markdown tables")
    parser.add_argument("--timeout", type=float, default=300, help="the benchmark's time limit in seconds")
    args = parser.parse_args()

    records = {}
    for record in json.loads(Path(args.results).read_text()):
        records.setdefault((record["solver"], record["vertices"]), []).append(record)
    sizes = sorted({n for _, n in records})
    games = {n: len(records[("recursive", n)]) for n in sizes}
    per_size = games[sizes[0]] if len(set(games.values())) == 1 else "up to %d" % max(games.values())

    Path(args.plots).mkdir(parents=True, exist_ok=True)
    described = "%d random parity games, %s for each of the %d vertex counts" % (
        sum(games.values()), per_size, len(sizes))
    plots = Path(args.plots)
    solved_by_vertex_count(records, sizes, described, args.timeout, plots / "solved_by_vertex_count.png")
    solved_within_time(records, sum(games.values()), described, args.timeout, plots / "solved_within_time.png")
    time_by_vertex_count(records, sizes, described, args.timeout, plots / "time_by_vertex_count.png")
    mean_time_by_vertex_count(records, sizes, described, args.timeout, plots / "mean_time_by_vertex_count.png")
    text = summary(records, sizes, per_size, args.timeout)
    Path(args.summary).write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
