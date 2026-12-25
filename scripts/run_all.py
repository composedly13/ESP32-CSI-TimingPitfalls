"""Recompute every table and the four figures of the paper from the ESP32-CSI-TimingPitfalls recordings.

    python scripts/run_all.py --data path/to/ESP32-CSI-TimingPitfalls/data --out results --figures figures

Writes one CSV per analysis and numbers.md to --out, and four PNG files to --figures. The first run parses the
original files, which takes most of the time, and keeps the frames in --cache (about 0.8 GB). An interrupted run
goes on from there; the folder can be deleted afterwards.
"""
import argparse
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from timingpitfalls import analysis as an  # noqa: E402
from timingpitfalls.io import Frames, read_meta  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="the dataset's data/ folder (A_rpi_20260916, B_laptop_20260923)")
    ap.add_argument("--out", default="results")
    ap.add_argument("--figures", default="figures")
    ap.add_argument("--cache", default="cache")
    ap.add_argument("--jobs", type=int, default=2, help="processes that parse the files, about 0.7 GB each")
    ap.add_argument("--no-figures", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    def log(s):
        print("%6.0f s  %s" % (time.time() - t0, s), flush=True)

    def save(df, name, digits=6):
        df.to_csv(os.path.join(a.out, name + ".csv"), index=False, float_format="%%.%df" % digits, lineterminator="\n")
        return df

    frames = Frames(a.data, a.cache, a.jobs, log)
    log("%d files" % len(frames.files))
    t = frames.timing()
    log("%d frames" % len(t))
    fill = save(an.fill_by_file(t), "fill_by_file")
    save(an.delay_by_file(t), "delay_by_file")
    c = an.Clocks(t)
    steps = save(c.steps.drop(columns="row"), "clock_steps")
    counts = save(c.counts, "step_candidates")
    bound = save(an.sync_interval_bound(c), "sync_interval_bound")
    slopes = save(an.drift(c), "drift")
    save(an.step_interpretation(c, slopes), "step_interpretation")
    save(an.estimator_stability(c), "estimator_stability")
    save(an.estimator_gap(c), "estimator_gap")
    save(an.offset_vs_line_node(c), "offset_vs_line_node")
    pair = save(an.offset_vs_line_pair(c), "offset_vs_line_pair")
    common = save(an.common_reference(c), "common_reference")
    rnd = save(an.rounding(c, fill), "rounding")
    save(an.arrival_gaps(c), "arrival_gaps")
    save(an.stalls(c), "stalls")
    save(an.burst_events(c), "burst_events")
    save(an.late_groups(c), "late_groups")
    writes = save(an.file_writes(c, read_meta(a.data, "B")), "file_writes")
    low = save(an.low_fill_files(c, fill), "low_fill_files")
    log("timing tables")
    win = an.Windows(frames)
    by_node = save(win.by_node(), "windows_by_node")
    by_pair = save(win.by_pair(), "windows_by_pair")
    chk = save(an.checks(t, c, win, fill, rnd), "checks")
    log("1 s windows")
    gaps, peak = an.gap_filling(frames)
    save(gaps, "gap_filling")
    save(peak, "peak_normalization", 7)
    fbn = save(an.frames_by_node(frames), "frames_by_node")
    log("gap filling")
    numbers(os.path.join(a.out, "numbers.md"), t, fill, steps, counts, bound, slopes, pair, common, rnd, writes, low,
            by_node, by_pair, chk, gaps, peak, fbn)
    if not a.no_figures:
        import figures
        figures.draw(c, win.pairs, fill, pair, a.figures)
        log("figures")


def numbers(path, t, fill, steps, counts, bound, slopes, pair, common, rnd, writes, low, by_node, by_pair, chk, gaps,
            peak, fbn):
    """numbers.md: the numbers quoted in the text, by topic."""
    L = ["# Numbers of the paper, recomputed from the recordings", ""]
    say, v = L.append, chk.set_index("item").value
    say("## Recordings")
    for rec, g in t.groupby("rec", observed=True):
        say("- recording %s: %d files, %d nodes, %s frames" % (rec, g.file.nunique(), g.node.nunique(), f"{len(g):,}"))
    say("- frames whose largest amplitude is 1: %s of %s" % (f"{peak.max_is_1.sum():,}", f"{peak.frames.sum():,}"))
    say("")
    say("## Fill rate of the 10 ms grid (%), per file and node")
    f = fill.assign(rec=["A" if "normal" in str(x) else "B" for x in fill.file])
    for rec in ("A", "B"):
        for base in ("arrival", "board"):
            z = f[(f.rec == rec) & (f.alignment == base) & (f.rule == "half_up")]
            m = z.groupby(z.file.astype(str)).fill.min()
            say("- recording %s, %s: lowest node of a file %.1f to %.1f, median file %.1f" % (
                rec, base, m.min(), m.max(), m.median()))
    say("")
    say("## Clock steps")
    say("| recording | node | time (KST) | board clock (ms) | delay (ms) |")
    say("|---|---|---|---|---|")
    for r in steps.itertuples():
        say("| %s | %d | %s | %+.0f | %+.0f |" % (r.rec, r.node, r.time_kst, r.board_step_ms, r.delay_change_ms))
    say("")
    say("- odd board intervals %d, confirmed steps %d" % (counts.odd_intervals.sum(), counts.steps.sum()))
    fills = [x for k, x in v.items() if "_node" in k and k.endswith("_fill")]
    sides = [x for k, x in v.items() if k.endswith("_minor_side_pct")]
    say("- fill rate of the stepping node in its file: at least %.2f%%" % min(fills))
    say("- frames left misaligned by one median per file: up to %.1f%%" % max(sides))
    say("- minutes without a step before the first one: " + ", ".join(
        "%s node %d %.1f" % (r.rec, r.node, r.minutes_without_step_before) for r in bound.itertuples()))
    say("- drift with the steps taken out (median, ppm): " + ", ".join(
        "%s node %d %.1f" % (r.rec, r.node, r.ppm_median) for r in slopes.itertuples()))
    say("- files whose lowest node is below 99%%: %d; stepped nodes in them: %s" % (len(low), ", ".join(
        "%s %s" % (r.file[13:17], r.stepped_nodes) for r in low.itertuples())))
    say("")
    say("## One offset or one line, recording B: node pairs misaligned by 5 ms or more (% of 10 s windows)")
    say("| data | span (min) | median, offset | median, line | minimum, offset | minimum, line |")
    say("|---|---|---|---|---|---|")
    for data in ("as_recorded", "steps_corrected"):
        z = pair[(pair.rec == "B") & (pair.data == data)].set_index(["span_s", "estimator"])
        for s in (60, 300, 1800, 6600):
            say("| %s | %d | %.1f | %.1f | %.1f | %.1f |" % (
                data.replace("_", " "), s / 60, z.offset_pct_ge5[s, "median"], z.line_pct_ge5[s, "median"],
                z.offset_pct_ge5[s, "min"], z.line_pct_ge5[s, "min"]))
    say("")
    say("Each estimator is judged against its own 10 s values, so the columns do not rank the estimators.")
    say("`common_reference.csv` compares them against the same values.")
    say("")
    say("## 1 s windows")
    n = by_node.set_index(["rec", "alignment"])
    p = by_pair.set_index(["rec", "alignment"])
    say("| | A, arrival | A, board | B, arrival | B, board |")
    say("|---|---|---|---|---|")
    keys = [("A", "arrival"), ("A", "board"), ("B", "arrival"), ("B", "board")]
    for name, tab, col, fmt in (("missing slots, mean", n, "missing_mean", "%.2f"),
                                ("windows with 20 or more missing (%)", n, "pct_win_ge20", "%.1f"),
                                ("last slot filled by all nodes (%)", n, "pct_last_slot_all_nodes", "%.1f"),
                                ("correlation, empty slots set to zero", p, "r_zero_mean", "%.3f"),
                                ("correlation, empty slots left out", p, "r_skip_mean", "%.3f")):
        say("| %s | " % name + " | ".join(fmt % tab.loc[k, col] for k in keys) + " |")
    say("")
    say("## Treatment of empty slots: mean correlation between nodes (share of windows with r >= 0.3)")
    say("| | A, arrival | A, board | B, arrival | B, board |")
    say("|---|---|---|---|---|")
    g = gaps.set_index(["rec", "alignment", "empty_slots"])
    for m, name in (("zero", "zero"), ("hold", "last value held"), ("linear", "linear interpolation"),
                    ("skip", "left out")):
        say("| %s | " % name + " | ".join("%.3f (%.1f%%)" % (g.mean_r[k + (m,)], g["pct_r_ge0.3"][k + (m,)])
                                          for k in keys) + " |")
    say("| earlier pipeline | " + " | ".join(
        "%.3f (%.1f%%)" % (g.mean_r[r, "pipeline", "zero"], g["pct_r_ge0.3"][r, "pipeline", "zero"]) if i == 0
        else "" for r in ("A", "B") for i in (0, 1)) + " |")
    say("")
    say("## Other")
    r = rnd.assign(rec=["A" if "normal" in x else "B" for x in rnd.file])
    for rec, z in r.groupby("rec"):
        say("- recording %s, np.round: %d of %d file-node pairs below 60%% filled, lowest %.1f%%" % (
            rec, (z["round"] < 60).sum(), len(z), z["round"].min()))
    say("- bursts of recording B: %d, %.2f to %.2f s, missing slots %.1f against %.1f" % (
        v.burst_events, v.burst_seconds_min, v.burst_seconds_max, v.burst_missing_mean, v.other_missing_mean))
    say("- frames more than 20 ms late: %.2f%% while a workbook was written, %.2f%% at other times" % (
        writes.late20_writing[0], writes.late20_other[0]))
    s = fbn.groupby(["rec", "node"])[["frames", "repeated", "low_corr_pairs", "pairs",
                                      "frames_with_further_zeros"]].sum()
    for k, z in s.iterrows():
        say("- %s node %d: %s frames, repeated %.1f%%, neighbours with r < 0.5 %.1f%%, further zeros %.1f%%" % (
            k[0], k[1], f"{z.frames:,}", 100 * z.repeated / z.frames, 100 * z.low_corr_pairs / z.pairs,
            100 * z.frames_with_further_zeros / z.frames))
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
