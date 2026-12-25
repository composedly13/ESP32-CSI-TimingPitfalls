"""The analyses of the two recordings, one function per table. Names in quotes are the files run_all.py writes."""
import itertools
import warnings

import numpy as np
import pandas as pd

from .clock import ESTIMATORS, correct_steps, fill_rates, find_steps, slot_index
from .grid import WIN, fill_gaps, nearest_per_slot, window_corr
from .io import USED, WRAP

KST = pd.Timedelta(hours=9)
SPANS_NODE = (("A", 60), ("A", 300), ("B", 60), ("B", 300), ("B", 600), ("B", 1800), ("B", 6600))
SPANS_PAIR = (("A", 60), ("A", 480), ("B", 60), ("B", 300), ("B", 600), ("B", 1800), ("B", 6600))


def kst(ms):
    return (pd.to_datetime(ms, unit="ms") + KST).dt.strftime("%H:%M:%S")


def pairs(columns):
    return list(itertools.combinations(columns, 2))


# ---------------------------------------------------------------- fill rate and delay of each file

def fill_by_file(t):
    """"fill_by_file": fill rate by alignment (arrival, board clock, board clock + median delay) and rounding rule."""
    rows = []
    for f, g in t.groupby("file", sort=True, observed=True):
        node = g.node.to_numpy()
        offset = g.node.map(g.groupby("node").delay.median()).to_numpy()
        board = g.board_ms.to_numpy()
        for base, x in (("arrival", g.rx_ms.to_numpy()), ("board_as_sent", board), ("board", board + offset)):
            for rule in ("round", "half_up"):
                rates, every, n = fill_rates(x, node, rule)
                rows += [(f, base, rule, k, v, every, n) for k, v in rates.items()]
    return pd.DataFrame(rows, columns=["file", "alignment", "rule", "node", "fill", "fill_all_nodes", "slots"])


def delay_by_file(t):
    """"delay_by_file": distribution of arrival minus board time."""
    g = t.groupby(["file", "node"], observed=True).delay
    q = g.quantile([.01, .05, .99]).unstack()
    out = g.agg(["size", "min", "median", "max"])
    out.columns = ["frames", "min", "median", "max"]
    return out.assign(p1=q[.01], p5=q[.05], p99=q[.99]).reset_index()


# ---------------------------------------------------------------- clock steps

class Clocks:
    """Timing in arrival order with the clock steps found and taken out."""

    def __init__(self, t):
        x = t.sort_values(["rec", "node", "rx_ms", "rx_seq"], kind="stable").reset_index(drop=True)
        steps, counts = [], []
        corrected = np.empty(len(x))
        for (rec, n), g in x.groupby(["rec", "node"], observed=True):
            s, odd, edge = find_steps(g.board_ms.to_numpy(), g.delay.to_numpy())
            a = g.index[0]
            corrected[a:a + len(g)] = correct_steps(g.delay.to_numpy(), s)
            counts.append((rec, n, len(g), odd, edge, len(s)))
            steps += [(rec, n, g.rx_ms.iloc[i], size, shift, a + i) for i, size, shift in s]
        x["corrected"] = corrected
        start = x.groupby("rec", observed=True).rx_ms.transform("min")
        x["s"] = (x.rx_ms - start) / 1000
        x["gap"] = x.groupby(["rec", "node"], observed=True).rx_ms.diff()
        x["late"] = x.corrected - x.groupby(["rec", "node", (x.s // 10).astype(int)],
                                            observed=True).corrected.transform("median")
        self.x = x
        self.steps = pd.DataFrame(steps, columns=["rec", "node", "rx_ms", "board_step_ms", "delay_change_ms", "row"])
        self.steps["time_kst"] = kst(self.steps.rx_ms)
        self.counts = pd.DataFrame(counts, columns=["rec", "node", "frames", "odd_intervals", "at_edge", "steps"])
        self._q = {}

    def estimates(self, col, window_s):
        """The four delay estimates of every node in windows of window_s seconds."""
        if (col, window_s) not in self._q:
            x = self.x
            q = x.groupby([x.rec.astype(str), "node", (x.s // window_s).astype(int).rename("w")])[col]
            q = q.quantile(list(ESTIMATORS.values())).unstack()
            q.columns = list(ESTIMATORS)
            self._q[col, window_s] = q
        return self._q[col, window_s]


def sync_interval_bound(c):
    """"sync_interval_bound": time without a step before the first one, and the board drift it would mean."""
    rows = []
    for (rec, n), s in c.steps.groupby(["rec", "node"], observed=True):
        s = s.iloc[0]
        first = c.x[(c.x.rec == rec) & (c.x.node == n)].rx_ms.iloc[0]
        minutes, size = (s.rx_ms - first) / 60000, s.board_step_ms
        rows.append((rec, n, size, minutes, size / (minutes * 60) * 1000, size / 3.6, size / 7.2))
    return pd.DataFrame(rows, columns=["rec", "node", "first_step_ms", "minutes_without_step_before",
                                       "board_ppm_bound", "board_ppm_if_1h", "board_ppm_if_2h"])


def drift(c):
    """"drift": slope of the delay over the whole recording, steps taken out, in ppm."""
    rows = []
    for (rec, n), g in c.estimates("corrected", 10).reset_index().groupby(["rec", "node"]):
        g = g.iloc[1:-1]
        rows.append((rec, n) + tuple(np.polyfit(g.w * 10., g[m], 1)[0] * 1000 for m in ESTIMATORS))
    return pd.DataFrame(rows, columns=["rec", "node"] + ["ppm_" + m for m in ESTIMATORS])


def step_interpretation(c, slopes):
    """"step_interpretation": board share of the drift if a step is the error of one hour (an assumption)."""
    h = c.steps.drop(columns="row").assign(rec=c.steps.rec.astype(str))
    h = h.merge(slopes[["rec", "node", "ppm_median"]], on=["rec", "node"])
    h["board_ppm_if_1h"] = h.board_step_ms / 3.6
    h["receiver_ppm_if_1h"] = h.ppm_median - h.board_ppm_if_1h
    end = c.x.groupby("rec", observed=True).rx_ms.max()
    h["next_due_after_end"] = [r.rx_ms + 3600000 > end[r.rec] for r in h.itertuples()]
    return h


# ---------------------------------------------------------------- delay estimators

def estimator_stability(c):
    """"estimator_stability": change of the node-pair offset between neighbouring windows, steps taken out."""
    rows = []
    for w in (1, 5, 10, 30, 60):
        q = c.estimates("corrected", w)
        for rec in ("A", "B"):
            for m in ESTIMATORS:
                u = q.loc[rec][m].unstack(0).iloc[1:-1]
                d = pd.concat([(u[a] - u[b]).diff().dropna() for a, b in pairs(u.columns)])
                rows.append((rec, w, m, d.std(), d.abs().quantile(.99), d.abs().max(), (d.abs() >= 5).mean() * 100))
    return pd.DataFrame(rows, columns=["rec", "window_s", "estimator", "sd_ms", "p99_abs_ms", "max_abs_ms",
                                       "pct_ge5ms"])


def estimator_gap(c):
    """"estimator_gap": how far the other estimators lie from the median, 1 min windows."""
    q, rows = c.estimates("corrected", 60), []
    for rec in ("A", "B"):
        for m in ("min", "p1", "p5"):
            u = (q.loc[rec]["median"] - q.loc[rec][m]).unstack(0).iloc[1:-1]
            d = pd.concat([u[a] - u[b] for a, b in pairs(u.columns)]).abs()
            v = u.stack()
            rows.append((rec, m, v.median(), v.min(), v.max(), d.median(), d.max()))
    return pd.DataFrame(rows, columns=["rec", "estimator", "median_minus_it_median", "median_minus_it_min",
                                       "median_minus_it_max", "pair_gap_median", "pair_gap_max"])


def _summary(r, with_max):
    r = np.abs(np.concatenate(r))
    out = [r.mean(), np.quantile(r, .95)] + ([r.max()] if with_max else [])
    return tuple(out + [(r >= 5).mean() * 100])


def offset_vs_line_node(c):
    """"offset_vs_line_node": residual of one offset and of one line per span.

    The reference is the same estimator in windows of 10 s.
    """
    rows = []
    for tag, col in (("steps_corrected", "corrected"), ("as_recorded", "delay")):
        q = c.estimates(col, 10).reset_index()
        for rec, span in SPANS_NODE:
            z = q[q.rec == rec]
            z = z[(z.w > 0) & (z.w < z.w.max())]
            for m in ESTIMATORS:
                const, line = [], []
                for _, g in z.groupby(["node", z.w * 10 // span]):
                    if len(g) < max(3, .8 * span / 10):
                        continue
                    x, y = g.w.to_numpy() * 10. + 5, g[m].to_numpy()
                    const.append(y - (np.min(y) if m == "min" else np.median(y)))
                    line.append(y - np.polyval(np.polyfit(x, y, 1), x))
                rows.append((tag, rec, span, m) + _summary(const, True) + _summary(line, True))
    return pd.DataFrame(rows, columns=["data", "rec", "span_s", "estimator", "offset_mean", "offset_p95", "offset_max",
                                       "offset_pct_ge5", "line_mean", "line_p95", "line_max", "line_pct_ge5"])


def _pair_residuals(z, span, m, ref):
    """Misalignment of node pairs when one offset / one line of estimator m covers each span; ref: 10 s values."""
    u = z.pivot(index="w", columns="node", values=m)
    truth = z.pivot(index="w", columns="node", values=ref)
    const, line = [], []
    for _, v in u.groupby(u.index * 10 // span):
        if len(v) < .8 * span / 10:
            continue
        h = truth.loc[v.index]
        x = v.index.to_numpy() * 10.
        a = h - (v.min() if m == "min" else v.median())
        b = h.astype(float).copy()
        for n in v:
            b[n] = h[n] - np.polyval(np.polyfit(x, v[n], 1), x)
        for i, j in pairs(v.columns):
            const.append((a[i] - a[j]).to_numpy())
            line.append((b[i] - b[j]).to_numpy())
    return const, line


def offset_vs_line_pair(c):
    """"offset_vs_line_pair": the same for node pairs; each estimator is judged against its own 10 s values."""
    rows = []
    for tag, col in (("steps_corrected", "corrected"), ("as_recorded", "delay")):
        q = c.estimates(col, 10).reset_index()
        for rec, span in SPANS_PAIR:
            z = q[q.rec == rec]
            z = z[(z.w > 0) & (z.w < z.w.max())]
            for m in ESTIMATORS:
                const, line = _pair_residuals(z, span, m, m)
                rows.append((tag, rec, span, m) + _summary(const, False) + _summary(line, False))
    return pd.DataFrame(rows, columns=["data", "rec", "span_s", "estimator", "offset_mean", "offset_p95",
                                       "offset_pct_ge5", "line_mean", "line_p95", "line_pct_ge5"])


def common_reference(c):
    """"common_reference": node pairs of recording B, all estimators judged against the same 10 s values."""
    q = c.estimates("corrected", 10).reset_index()
    z = q[q.rec == "B"]
    z = z[(z.w > 0) & (z.w < z.w.max())]
    rows = []
    for ref in ("median", "p5"):
        for span in (60, 300, 600, 1800, 6600):
            for m in ESTIMATORS:
                const, line = _pair_residuals(z, span, m, ref)
                a, b = _summary(const, False), _summary(line, False)
                rows.append((ref, span, m, a[0], a[2], b[0], b[2]))
    return pd.DataFrame(rows, columns=["reference", "span_s", "estimator", "offset_mean", "offset_pct_ge5",
                                       "line_mean", "line_pct_ge5"])


# ---------------------------------------------------------------- 1 s windows

class Windows:
    """1 s windows of every file under arrival-time and board-clock alignment, (t - t0 + 5) // 10 slots.

    nodes: missing slots, overwritten frames and variation per window and node; pairs: correlation of the mean
    amplitude of the 52 used subcarriers per window and node pair (a frame that comes later into the same slot
    replaces the earlier one); lags: correlation of whole files with one node shifted by up to 200 ms.
    """
    LAGS = np.arange(-20, 21)

    def __init__(self, frames, log=lambda s: None):
        nodes, prs, lags = [], [], []
        for rec, name, z in frames:
            rx, node = z["rx_ms"], z["node_id"]
            v_all = z["raw"][:, USED]
            mean = v_all.mean(1)
            board = z["ts_ms"] + np.round((rx - z["ts_ms"]) / WRAP).astype("int64") * WRAP
            delay = (rx - board).astype(float)
            t0 = rx.min()
            n = int((rx.max() - t0) // 1000) * WIN
            w = n // WIN
            for base in ("arrival", "board"):
                on_grid = {}
                for k in np.unique(node):
                    m = node == k
                    x = rx[m].astype(float) if base == "arrival" else board[m] + np.median(delay[m])
                    i = slot_index(x, t0)
                    ok = (i >= 0) & (i < n)
                    i = i[ok]
                    has = np.zeros(n, bool)
                    has[i] = True
                    s = np.zeros(n, np.float32)
                    s[i] = mean[m][ok]
                    v = np.zeros((n, len(USED)), np.float32)
                    v[i] = v_all[m][ok]
                    hw, vw = has.reshape(w, WIN), v.reshape(w, WIN, -1)
                    cnt = hw.sum(1)
                    with warnings.catch_warnings(), np.errstate(all="ignore"):
                        warnings.simplefilter("ignore")
                        sd_zero = np.median(vw.std(1), 1)
                        mu = vw.sum(1) / cnt[:, None]
                        sd_skip = np.median(np.sqrt(np.maximum((vw ** 2).sum(1) / cnt[:, None] - mu ** 2, 0)), 1)
                    lost = np.maximum(np.bincount(i, minlength=n).reshape(w, WIN) - 1, 0).sum(1)
                    on_grid[k] = (s, has)
                    nodes.append(pd.DataFrame({
                        "rec": rec, "file": name, "alignment": base, "node": k, "win": np.arange(w),
                        "missing": WIN - cnt, "overwritten": lost, "sd_zero": sd_zero, "sd_skip": sd_skip,
                        "last_slot": hw[:, -1]}))
                for a, b in pairs(sorted(on_grid)):
                    (sa, ha), (sb, hb) = on_grid[a], on_grid[b]
                    with np.errstate(all="ignore"):
                        prs.append(pd.DataFrame({
                            "rec": rec, "file": name, "alignment": base, "a": a, "b": b, "win": np.arange(w),
                            "r_zero": window_corr(sa.reshape(w, WIN), sb.reshape(w, WIN)),
                            "r_skip": window_corr(sa.reshape(w, WIN), sb.reshape(w, WIN), (ha & hb).reshape(w, WIN)),
                            "r_presence": window_corr(ha.reshape(w, WIN).astype(np.float32),
                                                      hb.reshape(w, WIN).astype(np.float32))}))
                    r = []
                    for g in self.LAGS:
                        p = slice(max(0, -g), n - max(0, g))
                        q = slice(max(0, g), n - max(0, -g))
                        m = ha[p] & hb[q]
                        r.append(np.corrcoef(sa[p][m], sb[q][m])[0, 1])
                    lags.append((rec, name, base, a, b) + tuple(r))
            log("windows: %s" % name)
        self.nodes = pd.concat(nodes, ignore_index=True)
        self.pairs = pd.concat(prs, ignore_index=True)
        self.lags = pd.DataFrame(lags, columns=["rec", "file", "alignment", "a", "b"] + [int(g) for g in self.LAGS])

    def by_node(self):
        """"windows_by_node"."""
        g = self.nodes.groupby(["rec", "alignment"])
        every = self.nodes.groupby(["rec", "alignment", "file", "win"]).last_slot.all().groupby(level=[0, 1]).mean()
        out = pd.DataFrame({
            "windows": g.size(), "missing_mean": g.missing.mean(), "missing_p50": g.missing.median(),
            "missing_p95": g.missing.quantile(.95), "missing_max": g.missing.max(),
            "pct_win_any_missing": g.missing.apply(lambda s: (s > 0).mean() * 100),
            "pct_win_ge10": g.missing.apply(lambda s: (s >= 10).mean() * 100),
            "pct_win_ge20": g.missing.apply(lambda s: (s >= 20).mean() * 100),
            "overwritten_mean": g.overwritten.mean(), "sd_zero": g.sd_zero.median(), "sd_skip": g.sd_skip.median(),
            "pct_last_slot_all_nodes": every * 100})
        return out.reset_index().sort_values(["rec", "alignment"], ascending=[True, False]).reset_index(drop=True)

    def by_pair(self):
        """"windows_by_pair": mean and SD of the correlation; empty slots set to zero, left out, and slot presence."""
        g = self.pairs.groupby(["rec", "alignment"])[["r_zero", "r_skip", "r_presence"]].agg(["mean", "std"])
        g.columns = ["%s_%s" % c for c in g.columns]
        g = g.reset_index()
        return g.sort_values(["rec", "alignment"], ascending=[True, False]).reset_index(drop=True)


def gap_filling(frames, log=lambda s: None):
    """"gap_filling" and "peak_normalization".

    Correlation between nodes by treatment of the empty slots: zero, last value held, linear interpolation, left out.
    Where two frames share a slot, the one closer to its centre is kept. "pipeline" is the rule of our earlier
    pipeline: arrival time, np.round and zeros.
    """
    rows, peak = [], []
    for rec, name, z in frames:
        rx, node = z["rx_ms"].astype(float), z["node_id"]
        mx = z["raw"].max(1)
        peak.append((name, len(mx), (np.abs(mx - 1) < 1e-4).sum(), mx.min(), mx.max()))
        mean = z["raw"][:, USED].mean(1).astype(float)
        board = z["ts_ms"] + np.round((rx - z["ts_ms"]) / WRAP).astype("int64") * WRAP
        delay = rx - board
        t0 = rx.min()
        n = int((rx.max() - t0) // 1000) * WIN
        w = n // WIN
        for base in ("arrival", "board", "pipeline"):
            on_grid = {}
            for k in np.unique(node):
                m = node == k
                x = (board[m] + np.median(delay[m]) if base == "board" else rx[m]) - t0
                i = slot_index(x, 0, "round" if base == "pipeline" else "half_up")
                ok = (i >= 0) & (i < n)
                i, y = nearest_per_slot(x[ok], i[ok], mean[m][ok])
                on_grid[k] = {key: v.reshape(w, WIN) for key, v in fill_gaps(i, y, n).items()}
            for a, b in pairs(sorted(on_grid)):
                p, q = on_grid[a], on_grid[b]
                with np.errstate(all="ignore"):
                    r = {m: window_corr(p[m], q[m]) for m in
                         (("zero",) if base == "pipeline" else ("zero", "hold", "linear"))}
                    if base != "pipeline":
                        r["skip"] = window_corr(p["zero"], q["zero"], p["present"] & q["present"])
                for m, v in r.items():
                    rows.append((rec, base, m, name, np.nansum(v), np.isfinite(v).sum(), np.nansum(v ** 2),
                                 (v >= .3).sum()))
        log("gap filling: %s" % name)
    o = pd.DataFrame(rows, columns=["rec", "alignment", "empty_slots", "file", "s", "n", "s2", "high"])
    key = ["rec", "alignment", "empty_slots"]
    g = o.groupby(key)[["s", "n", "s2", "high"]].sum()
    f = o.groupby(key + ["file"])[["s", "n"]].sum()
    f = (f.s / f.n).groupby(level=[0, 1, 2]).agg(["min", "max"])
    t = pd.DataFrame({"mean_r": g.s / g.n, "sd_r": np.sqrt(g.s2 / g.n - (g.s / g.n) ** 2),
                      "pct_r_ge0.3": g.high / g.n * 100, "file_mean_min": f["min"], "file_mean_max": f["max"]})
    return t.reset_index(), pd.DataFrame(peak, columns=["file", "frames", "max_is_1", "max_min", "max_max"])


# ---------------------------------------------------------------- pitfalls

def rounding(c, fill):
    """"rounding": board-clock fill rate by rounding rule; node_phase centres the slots on each node's own frames."""
    f = fill[fill.alignment == "board"].copy()
    f["file"] = f.file.astype(str)
    b = f.pivot_table(index=["file", "node"], columns="rule", values="fill").reset_index()
    rows = []
    for (name, n), g in c.x.groupby(["file", "node"], observed=True):
        x = g.board_ms.to_numpy() + np.floor(g.delay.median())
        phase = np.bincount((x % 10).astype(int), minlength=10).argmax()
        a = np.floor((x - phase + 5) / 10).astype("int64")
        rows.append((name, n, len(np.unique(a)) / (a.max() - a.min() + 1) * 100))
    return b.merge(pd.DataFrame(rows, columns=["file", "node", "node_phase"]), on=["file", "node"])


def arrival_gaps(c):
    """"arrival_gaps": irregular arrivals of each recording."""
    rows = []
    for rec, g in c.x.groupby("rec", observed=True):
        rows.append((rec, len(g), (g.gap <= 2).mean() * 100, (g.gap >= 20).mean() * 100, (g.gap >= 50).sum(),
                     g.gap.max(), (g.late.abs() > 5).mean() * 100, (g.late > 20).mean() * 100,
                     (g.late > 50).mean() * 100, g.late.max()))
    return pd.DataFrame(rows, columns=["rec", "frames", "pct_gap_le2", "pct_gap_ge20", "n_gap_ge50", "max_gap",
                                       "pct_dev_gt5ms", "pct_late_gt20", "pct_late_gt50", "max_late"])


def stalls(c):
    """"stalls": groups of arrival gaps of 50 ms or more, less than 0.5 s apart."""
    z = c.x[c.x.gap >= 50].sort_values(["rec", "rx_ms"])
    e = (z.groupby("rec", observed=True).rx_ms.diff().fillna(1e9) > 500).cumsum().rename("group")
    g = z.groupby(["rec", e], observed=True).agg(t=("rx_ms", "min"), nodes=("node", "nunique"), gaps=("node", "size"),
                                                 gap_max=("gap", "max")).reset_index()
    return g.assign(time_kst=kst(g.t))


def burst_events(c):
    """"burst_events": gaps of 50 ms or more in recording B, grouped when less than 1 s apart.

    counted: all four nodes and more than 50 gaps.
    """
    x = c.x[c.x.rec == "B"]
    z = x[x.gap >= 50].sort_values("rx_ms")
    e = (z.rx_ms.diff().fillna(1e9) > 1000).cumsum().rename("e")
    b = z.groupby(e).agg(t0=("rx_ms", "min"), t1=("rx_ms", "max"), gaps=("rx_ms", "size"), nodes=("node", "nunique"),
                         gap_median=("gap", "median"), gap_max=("gap", "max")).reset_index(drop=True)
    b["seconds"] = (b.t1 - b.t0) / 1000
    b["time_kst"] = kst(b.t0)
    b["minute"] = (b.t0 - x.rx_ms.min()) / 60000
    b["counted"] = (b.nodes == 4) & (b.gaps > 50)
    return b


def late_groups(c):
    """"late_groups": groups of frames more than 60 ms late in recording B, less than 10 s apart."""
    x = c.x[c.x.rec == "B"]
    u = x[x.late > 60].sort_values("rx_ms")
    e = (u.rx_ms.diff().fillna(1e9) > 10000).cumsum().rename("e")
    g = u.groupby(e).agg(t0=("rx_ms", "min"), t1=("rx_ms", "max"), frames=("rx_ms", "size"), nodes=("node", "nunique"),
                         late_max=("late", "max")).reset_index(drop=True)
    g["minute"] = (g.t0 - x.rx_ms.min()) / 60000
    g["seconds"] = (g.t1 - g.t0) / 1000
    return g


def file_writes(c, meta):
    """"file_writes": late frames of recording B while the host was writing a workbook, and at other times."""
    x = c.x[c.x.rec == "B"]
    t = (pd.to_datetime(x.rx_ms, unit="ms") + KST).to_numpy()
    busy = np.zeros(len(x), bool)
    for f in meta["files"]:
        end = pd.Timestamp(f["written_at"])
        busy |= (t >= np.datetime64(end - pd.Timedelta(seconds=f["write_s"]))) & (t <= np.datetime64(end))
    late = x.late.to_numpy()
    return pd.DataFrame({"pct_time_writing": [busy.mean() * 100],
                         "dev5_writing": [(np.abs(late[busy]) > 5).mean() * 100],
                         "dev5_other": [(np.abs(late[~busy]) > 5).mean() * 100],
                         "late20_writing": [(late[busy] > 20).mean() * 100],
                         "late20_other": [(late[~busy] > 20).mean() * 100]})


def low_fill_files(c, fill):
    """"low_fill_files": files whose lowest board-clock fill rate is below 99%, and the nodes that stepped in them."""
    y = fill[(fill.alignment == "board") & (fill.rule == "half_up")].reset_index(drop=True)
    y["file"] = y.file.astype(str)
    low = y.loc[y.groupby("file").fill.idxmin()]
    low = low[low.fill < 99][["file", "node", "fill"]].rename(columns={"node": "lowest_node"})
    where = c.steps.assign(file=[str(c.x.file.iloc[i]) for i in c.steps.row])
    where = where.groupby("file").node.apply(lambda s: " ".join(map(str, s)))
    low["stepped_nodes"] = low.file.map(where).fillna("-")
    return low


def frames_by_node(frames):
    """"frames_by_node": repeated frames, mixed frame shapes and further zeros, per file and node."""
    rows = []
    zero = [i for i in range(64) if i not in USED]
    for rec, name, z in frames:
        for k in np.unique(z["node_id"]):
            m = z["node_id"] == k
            v = z["raw"][m][np.argsort(z["ts_ms"][m], kind="stable")]
            same = np.r_[False, (v[1:] == v[:-1]).all(1)]
            u = v[~same][:, USED]
            u = u - u.mean(1, keepdims=True)
            u /= np.sqrt((u ** 2).sum(1, keepdims=True))
            r = (u[1:] * u[:-1]).sum(1)
            rows.append((rec, name, k, len(v), same.sum(), (r < .5).sum(), len(r), bool((v[:, zero] == 0).all()),
                         (v[:, USED] == 0).any(1).sum()))
    return pd.DataFrame(rows, columns=["rec", "file", "node", "frames", "repeated", "low_corr_pairs", "pairs",
                                       "guard_all_zero", "frames_with_further_zeros"])


def checks(t, c, win, fill, rnd):
    """"checks": single numbers quoted in the text."""
    out = []
    x = c.x[c.x.rec == "B"]
    z = x[x.gap >= 50].sort_values("rx_ms")
    e = (z.rx_ms.diff().fillna(1e9) > 500).cumsum().rename("e")
    q = z.groupby(e).agg(t0=("rx_ms", "min"), t1=("rx_ms", "max"), n=("rx_ms", "size"), g=("gap", "median"),
                         nodes=("node", "nunique"))
    q = q[q.n > 50]
    sec = (q.t1 - q.t0) / 1000
    out += [("burst_events", len(q)), ("burst_seconds_min", sec.min()), ("burst_seconds_max", sec.max()),
            ("burst_gap_median_min", q.g.min()), ("burst_gap_median_max", q.g.max()),
            ("burst_nodes_min", q.nodes.min())]
    w = win.nodes[(win.nodes.rec == "B") & (win.nodes.alignment == "arrival")]
    start = t.groupby("file", observed=True).rx_ms.min()
    ts = w.file.map({str(k): v for k, v in start.items()}).to_numpy() + w.win.to_numpy() * 1000
    hit = np.zeros(len(w), bool)
    for u in q.itertuples():
        hit |= (ts + 1000 > u.t0) & (ts < u.t1)
    out += [("burst_missing_mean", w.missing[hit].mean()), ("other_missing_mean", w.missing[~hit].mean())]
    # files with a step: frames left on the smaller side when one median corrects the file, and the fill rate
    board = fill[(fill.alignment == "board") & (fill.rule == "half_up")]
    for s in c.steps.itertuples():
        name = str(c.x.file.iloc[s.row])
        g = c.x[(c.x.file == name) & (c.x.node == s.node)]
        a = (g.index < s.row).mean()
        out += [("%s_node%d_minor_side_pct" % (name, s.node), min(a, 1 - a) * 100),
                ("%s_node%d_fill" % (name, s.node), board[(board.file == name) & (board.node == s.node)].fill.iloc[0])]
    late = t.delay - t.groupby(["file", "node"], observed=True).delay.transform("median")
    out.append(("frames_late_gt300ms", int((late > 300).sum())))
    for base in ("arrival", "board"):
        v = win.pairs[(win.pairs.rec == "B") & (win.pairs.alignment == base)].groupby("file").r_zero.mean()
        out += [("r_zero_file_mean_min_" + base, v.min()), ("r_zero_file_mean_max_" + base, v.max())]
        for rec in ("A", "B"):
            m = win.lags[(win.lags.rec == rec) & (win.lags.alignment == base)][[int(g) for g in win.LAGS]].mean()
            out.append(("lag_corr_absmax_%s_%s" % (rec, base), m.abs().max()))
    out += [("node_phase_ge99.5", (rnd.node_phase.round(3) >= 99.5).sum()), ("node_phase_n", len(rnd)),
            ("node_phase_min", rnd.node_phase.min())]
    # change of the median delay between two files 111 min apart, and the slope of that line
    for n in (1, 2, 3, 4):
        a, b = [t[(t.file == "csi_20260923_%s_empty_room" % h) & (t.node == n)] for h in ("2203", "2354")]
        d = b.delay.median() - a.delay.median()
        out += [("delay_increase_ms_node%d" % n, d),
                ("end_to_end_ppm_node%d" % n, d / (b.rx_ms.median() - a.rx_ms.median()) * 1e6)]
    return pd.DataFrame(out, columns=["item", "value"])
