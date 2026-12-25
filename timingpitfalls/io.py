"""Read the original recordings of the ESP32-CSI-TimingPitfalls dataset.

Recording A is a set of one-minute CSV files, recording B a set of one-minute Excel workbooks (sheet ``csi``). Both
have the same 195 columns: ``stream_id, node_id, ts_ms, raw_0..63, resp_0..63, heart_0..63``.
"""
import json
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd

RECORDINGS = {"A": "A_rpi_20260916", "B": "B_laptop_20260923"}
WRAP = 2 ** 32            # ts_ms holds the low 32 bits of the board's Unix time in ms
WRAPS_2026 = 416          # so in these recordings the board time is ts_ms + 416 * 2**32
RAW = ["raw_%d" % i for i in range(64)]
ALWAYS_ZERO = [0, 1, 2, 3, 4, 5, 32, 59, 60, 61, 62, 63]   # subcarriers without signal
USED = [i for i in range(64) if i not in ALWAYS_ZERO]


def board_time(ts_ms, wraps=WRAPS_2026):
    """Board time in Unix ms from the 32-bit ts_ms column."""
    return np.asarray(ts_ms, dtype=np.int64) + wraps * WRAP


def read_file(path, bands=False):
    """One recording file as a DataFrame, in file order.

    Columns: rx_ms (arrival time at the host, Unix ms), rx_seq (counter within that ms), node_id, ts_ms (as sent),
    board_ms (board time, Unix ms) and raw_0..63; with ``bands=True`` also resp_0..63 and heart_0..63.
    """
    path = str(path)
    cols = ["stream_id", "node_id", "ts_ms"] + RAW
    if bands:
        cols += ["%s_%d" % (b, i) for b in ("resp", "heart") for i in range(64)]
    if path.lower().endswith(".xlsx"):
        from python_calamine import CalamineWorkbook
        rows = CalamineWorkbook.from_path(path).get_sheet_by_name("csi").to_python()
        where = [rows[0].index(c) for c in cols]
        d = pd.DataFrame({c: [r[i] for r in rows[1:]] for c, i in zip(cols, where)})
    else:
        d = pd.read_csv(path, usecols=cols)[cols]
    stream = d.stream_id.astype(str).str.split("-", expand=True).astype("int64")
    head = pd.DataFrame({"rx_ms": stream[0], "rx_seq": stream[1], "node_id": d.node_id.astype("int64"),
                         "ts_ms": d.ts_ms.astype("int64")})
    head["board_ms"] = board_time(head.ts_ms)
    return pd.concat([head, d[cols[3:]].astype("float32")], axis=1)


def list_files(data):
    """(recording, file name without extension, path) of every file, in time order."""
    out = []
    for rec, folder in RECORDINGS.items():
        d = os.path.join(data, folder)
        for f in sorted(os.listdir(d)):
            stem, ext = os.path.splitext(f)
            if ext in (".csv", ".xlsx") and f.startswith("csi_"):
                out.append((rec, stem, os.path.join(d, f)))
    return out


def read_meta(data, rec):
    with open(os.path.join(data, RECORDINGS[rec], "meta.json"), encoding="utf-8") as f:
        return json.load(f)


def _convert(job):
    src, dst = job
    d = read_file(src)
    tmp = dst + ".tmp.npz"
    np.savez(tmp, rx_ms=d.rx_ms.to_numpy(), rx_seq=d.rx_seq.to_numpy(), node_id=d.node_id.to_numpy(),
             ts_ms=d.ts_ms.to_numpy(), raw=d[RAW].to_numpy(np.float32))
    os.replace(tmp, dst)
    return dst


class Frames:
    """The frames of all files. Each original file is parsed once and kept as .npz in a cache folder."""

    def __init__(self, data, cache, jobs=2, log=lambda s: None):
        os.makedirs(cache, exist_ok=True)
        self.files = [(rec, name, os.path.join(cache, name + ".npz")) for rec, name, _ in list_files(data)]
        todo = [(src, dst) for (_, _, src), (_, _, dst) in zip(list_files(data), self.files)
                if not os.path.exists(dst)]
        if todo:
            with Pool(jobs) as pool:
                for i, dst in enumerate(pool.imap(_convert, todo), 1):
                    log("read %d of %d: %s" % (i, len(todo), os.path.basename(dst)[:-4]))

    def __iter__(self):
        for rec, name, path in self.files:
            with np.load(path) as z:
                yield rec, name, {k: z[k] for k in z.files}

    def timing(self):
        """Timing of every frame: rec, file, rx_ms, rx_seq, node, board_ms and the delay rx_ms - board_ms."""
        parts, names = [], [f[1] for f in self.files]
        for k, (rec, _, path) in enumerate(self.files):
            with np.load(path) as z:
                parts.append(pd.DataFrame({"rec": rec, "file": k, "rx_ms": z["rx_ms"], "rx_seq": z["rx_seq"],
                                           "node": z["node_id"], "board_ms": board_time(z["ts_ms"])}))
        t = pd.concat(parts, ignore_index=True)
        t["rec"] = pd.Categorical(t.rec, categories=list(RECORDINGS))
        t["file"] = pd.Categorical.from_codes(t.file, categories=names)
        t["delay"] = (t.rx_ms - t.board_ms).astype(float)
        return t
