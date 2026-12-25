"""The four figures of the paper. run_all.py calls draw() with the tables that it has just computed."""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

BLUE, ORANGE, GREY, MAGENTA = "#1F5FA8", "#C8701A", "#5A5A5A", "#C2185B"
REC_A, REC_B = "Recording A (Raspberry Pi receiver)", "Recording B (laptop receiver)"
ARRIVAL, BOARD = "Arrival-time alignment", "Board-clock alignment"


def style():
    have = {f.name for f in fm.fontManager.ttflist}
    font = next(f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in have)
    plt.rcParams.update({"font.family": font, "axes.unicode_minus": True, "font.size": 9, "axes.labelsize": 9,
                         "axes.titlesize": 9, "axes.titlelocation": "left", "legend.fontsize": 8,
                         "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                         "savefig.bbox": "standard"})


def steps(clocks, path):
    """Arrival minus board time of every node of recording B, with the clock steps."""
    x, s = clocks.x[clocks.x.rec == "B"], clocks.steps[clocks.steps.rec == "B"]
    t0 = x.rx_ms.min()
    fig, ax = plt.subplots(4, 1, figsize=(7.2, 6.6), sharex=True, layout="constrained")
    for n, a in zip((1, 2, 3, 4), ax):
        g = x[x.node == n]
        h = a.hist2d((g.rx_ms - t0).to_numpy() / 60000, g.delay.to_numpy(), bins=[452, np.arange(95, 300, 1)],
                     norm=LogNorm(1, 2000), cmap="viridis", rasterized=True)
        for r in s[s.node == n].itertuples():
            m = (r.rx_ms - t0) / 60000
            a.axvline(m, color=MAGENTA, lw=1, ls="--")
            a.text(m + .8, 98, "+%.0f ms" % r.board_step_ms, color=MAGENTA, va="bottom", fontsize=8)
        a.set_ylim(95, 299)
        a.set_xlim(0, 113)
        a.set_yticks([100, 150, 200, 250])
        a.set_title("Node %d" % n)
    ax[-1].set_xlabel("Time since start of recording B (min)")
    fig.supylabel("Arrival \u2212 board time (ms)", fontsize=9)
    cb = fig.colorbar(h[3], ax=ax, label="Frames per bin", shrink=.5)
    cb.set_ticks([1, 10, 100, 1000], labels=["1", "10", "100", "1000"])
    fig.savefig(path)
    plt.close(fig)


def zero_fill_corr(pairs, path):
    """Correlation between nodes in 1 s windows of recording B, empty slots set to zero and left out."""
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True, layout="constrained")
    fig.get_layout_engine().set(wspace=.06)
    bins = np.linspace(-1, 1, 81)
    for a, v, title in ((ax[0], "r_zero", "Empty slots set to zero"), (ax[1], "r_skip", "Empty slots excluded")):
        for base, c, ls in (("arrival", ORANGE, "-"), ("board", BLUE, "--")):
            y = pairs[(pairs.rec == "B") & (pairs.alignment == base)][v].dropna()
            a.stairs(np.histogram(y, bins)[0] / len(y) * 100, bins, color=c, ls=ls, lw=1.5)
        a.set_title(title)
        a.set_xlabel("Inter-node correlation (1 s window)")
        a.set_xlim(-1, 1)
        a.set_ylim(0, None)
        a.set_xticks([-1, -.5, 0, .5, 1])
    ax[0].set_ylabel("Windows (%)")
    lines = [plt.Line2D([], [], color=c, ls=s, lw=1.5) for c, s in ((ORANGE, "-"), (BLUE, "--"))]
    fig.legend(lines, [ARRIVAL, BOARD], loc="outside lower center", ncols=2, handlelength=2.6)
    fig.savefig(path)
    plt.close(fig)


def fill(table, path):
    """Fill rate of the lowest node in each one-minute file."""
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), width_ratios=[1, 1.7], layout="constrained", sharey=True)
    for ax, tag, start, title in zip(axes, ("normal_empty", "empty_room"), (13 * 60 + 52, 22 * 60 + 2),
                                     (REC_A, REC_B)):
        z = table[table.file.astype(str).str.contains(tag) & (table.rule == "half_up")]
        for base, c, m, name in (("arrival", ORANGE, "o", ARRIVAL), ("board", BLUE, "s", BOARD)):
            y = z[z.alignment == base].assign(file=z.file.astype(str)).groupby("file").fill.min()
            hh = y.index.str[13:17].astype(int)
            ax.plot(hh // 100 * 60 + hh % 100 - start, y.to_numpy(), m + "-", ms=2.6, lw=.8, color=c, label=name)
        ax.set_title(title)
        ax.set_xlabel("Time since start (min)")
    axes[0].set_ylabel("Fill rate of lowest node (%)")
    axes[0].set_ylim(68, 102)
    axes[0].set_xticks(range(0, 10, 3))
    fig.legend(*axes[1].get_legend_handles_labels(), loc="outside lower center", ncols=2)
    fig.savefig(path)
    plt.close(fig)


def offset_vs_line(table, path):
    """Share of misaligned 10 s windows when one offset or one line covers each span of recording B."""
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True, layout="constrained")
    for ax, data, title in zip(axes, ("as_recorded", "steps_corrected"), ("Steps kept", "Steps corrected")):
        z = table[(table.data == data) & (table.rec == "B")]
        for m, c, k, name in (("median", BLUE, "o", "Median"), ("p5", GREY, "^", "5th percentile"),
                              ("min", ORANGE, "s", "Minimum")):
            y = z[z.estimator == m]
            ax.plot(y.span_s / 60, y.offset_pct_ge5, k + "-", color=c, ms=4, lw=1.2, label=name + ", one offset")
            ax.plot(y.span_s / 60, y.line_pct_ge5, k + "--", color=c, ms=4, lw=1.2, mfc="white",
                    label=name + ", one line")
        ax.set_xscale("log")
        ax.set_xticks([1, 5, 10, 30, 110], ["1", "5", "10", "30", "110"])
        ax.minorticks_off()
        ax.set_title(title)
        ax.set_xlabel("Segment covered by one offset or line (min)")
    axes[0].set_ylabel("10 s windows misaligned by \u22655 ms (%)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncols=3)
    fig.savefig(path)
    plt.close(fig)


def draw(clocks, pairs, fill_table, offset_table, out):
    os.makedirs(out, exist_ok=True)
    style()
    steps(clocks, os.path.join(out, "fig_steps_en_v1.png"))
    zero_fill_corr(pairs, os.path.join(out, "fig_zero_fill_corr_en_v1.png"))
    fill(fill_table, os.path.join(out, "fig_fill_en_v1.png"))
    offset_vs_line(offset_table, os.path.join(out, "fig_const_vs_line_en_v1.png"))
