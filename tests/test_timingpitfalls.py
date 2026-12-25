"""Unit tests on synthetic frames: no recordings needed."""
import os
import tempfile
import unittest
import zipfile

import numpy as np
import pandas as pd

from timingpitfalls import board_time, correct_steps, fill_rates, find_steps, read_file, slot_index
from timingpitfalls import analysis as an
from timingpitfalls.grid import fill_gaps, nearest_per_slot, window_corr
from timingpitfalls.io import RAW, WRAP

T0 = 1790168534000


def node_clock(n=6000, step_at=None, step=0, delay=150, seed=1):
    """Board time of one node at 100 Hz and its delay with a little jitter; the board clock steps at one frame."""
    rng = np.random.default_rng(seed)
    true = T0 + 10 * np.arange(n)
    board = true.copy()
    if step_at is not None:
        board[step_at:] += step
    arrival = true + delay + rng.integers(0, 3, n)
    return arrival, board, (arrival - board).astype(float)


class Clock(unittest.TestCase):
    def test_board_time(self):
        self.assertEqual(int(board_time([T0 % WRAP])[0]), T0)

    def test_rounding_to_even_halves_the_fill_rate(self):
        t = np.r_[0, 5 + 10 * np.arange(1000)]        # one node on the grid, the other exactly between two slots
        node = np.r_[1, np.full(1000, 2)]
        self.assertAlmostEqual(fill_rates(t, node, "round")[0][2], 50, delta=0.2)
        self.assertGreater(fill_rates(t, node, "half_up")[0][2], 99.8)
        self.assertEqual(slot_index([4, 5, 14, 15], 0).tolist(), [0, 1, 1, 2])

    def test_step_is_found_and_corrected(self):
        for size in (-101, 4, 38):
            _, board, delay = node_clock(step_at=2500, step=size)
            steps, odd, edge = find_steps(board, delay)
            self.assertEqual([(i, s) for i, s, _ in steps], [(2500, size)])
            self.assertEqual((odd, edge), (1, 0))
            d = correct_steps(delay, steps)
            self.assertAlmostEqual(np.median(d[:2500]), np.median(d[2500:]), delta=1)

    def test_lost_frames_are_not_a_step(self):
        _, board, delay = node_clock()
        keep = np.ones(len(board), bool)
        keep[3000:3004] = False
        steps, odd, _ = find_steps(board[keep], delay[keep])
        self.assertEqual((steps, odd), ([], 1))

    def test_fill_rate_does_not_show_a_step(self):
        _, board, delay = node_clock(step_at=2500, step=56)
        rates, _, _ = fill_rates(board + np.median(delay), np.ones(len(board)))
        self.assertGreater(rates[1], 99)


class Grid(unittest.TestCase):
    def test_zero_fill_makes_correlation(self):
        rng = np.random.default_rng(2)
        shape = (300, 100)
        a, b = (0.5 + 0.02 * rng.standard_normal(shape) for _ in range(2))
        present = rng.random(shape) > 0.12            # the same slots are empty in both nodes
        self.assertGreater(np.nanmean(window_corr(a * present, b * present)), 0.9)
        self.assertLess(abs(np.nanmean(window_corr(a, b, present))), 0.03)
        filled = []
        for x in (a, b):
            i = np.flatnonzero(present.ravel())
            filled.append(fill_gaps(i, x.ravel()[i], x.size))
        for how in ("hold", "linear"):
            r = window_corr(*(f[how].reshape(shape) for f in filled))
            self.assertLess(abs(np.nanmean(r)), 0.03)

    def test_nearest_frame_is_kept(self):
        i, y = nearest_per_slot(np.array([1., 4., 11.]), np.array([0, 0, 1]), np.array([7., 8., 9.]))
        self.assertEqual((i.tolist(), y.tolist()), ([0, 1], [7., 9.]))


class Tables(unittest.TestCase):
    def timing(self):
        parts = []
        for rec, name, nodes in (("A", "a_normal_empty", 3), ("B", "b_empty_room", 4)):
            for n in range(1, nodes + 1):
                at, size = (3000, 24) if (rec, n) == ("B", 2) else (None, 0)
                rx, board, delay = node_clock(12000, at, size, 150 + n, seed=n)
                parts.append(pd.DataFrame({"rec": rec, "file": name, "rx_ms": rx, "rx_seq": 0, "node": n,
                                           "board_ms": board, "delay": delay}))
        t = pd.concat(parts, ignore_index=True)
        return t.assign(rec=pd.Categorical(t.rec), file=pd.Categorical(t.file))

    def test_steps_and_offsets(self):
        t = self.timing()
        c = an.Clocks(t)
        self.assertEqual(c.steps[["rec", "node", "board_step_ms"]].to_numpy().tolist(), [["B", 2, 24.0]])
        self.assertEqual(int(c.counts.odd_intervals.sum()), 1)
        s = an.estimator_stability(c)
        self.assertLess(s[s.estimator == "median"].sd_ms.max(), 1)
        f = an.fill_by_file(t)
        self.assertGreater(f[(f.alignment == "board") & (f.rule == "half_up")].fill.min(), 99)


class Reader(unittest.TestCase):
    def rows(self):
        head = ["stream_id", "node_id", "ts_ms"] + RAW + [
            "%s_%d" % (b, i) for b in ("resp", "heart") for i in range(64)]
        body = []
        for k in range(3):
            body.append(["%d-%d" % (T0 + 150, k), k + 1, T0 % WRAP + k] + [round(i / 63, 6) for i in range(64)]
                        + [0.25] * 128)
        return head, body

    def check(self, path):
        d = read_file(path, bands=True)
        self.assertEqual(d.shape, (3, 5 + 192))
        self.assertEqual(d.rx_ms.tolist(), [T0 + 150] * 3)
        self.assertEqual(d.rx_seq.tolist(), [0, 1, 2])
        self.assertEqual(d.node_id.tolist(), [1, 2, 3])
        self.assertEqual(d.board_ms.tolist(), [T0, T0 + 1, T0 + 2])
        self.assertEqual(float(d.raw_63.iloc[0]), 1.0)
        self.assertEqual(read_file(path).shape, (3, 5 + 64))

    def test_csv(self):
        head, body = self.rows()
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "a.csv")
            pd.DataFrame(body, columns=head).to_csv(path, index=False)
            self.check(path)

    def test_xlsx(self):
        """A minimal workbook with the sheets csi and meta."""
        head, body = self.rows()
        ns = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
        rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
        pkg = "http://schemas.openxmlformats.org/package/2006"

        def cell(v):
            if isinstance(v, str):
                return '<c t="inlineStr"><is><t>%s</t></is></c>' % v
            return "<c><v>%r</v></c>" % v

        def sheet(rows):
            return '<worksheet %s><sheetData>%s</sheetData></worksheet>' % (
                ns, "".join("<row>%s</row>" % "".join(map(cell, r)) for r in rows))

        def relations(items):
            return '<Relationships xmlns="%s/relationships">%s</Relationships>' % (pkg, "".join(
                '<Relationship Id="rId%d" Type="%s/%s" Target="%s"/>' % (i, rel, kind, to)
                for i, (kind, to) in enumerate(items, 1)))

        main = "application/vnd.openxmlformats-officedocument.spreadsheetml."
        files = {
            "[Content_Types].xml": '<Types xmlns="%s/content-types"><Default Extension="rels" ContentType='
                                   '"application/vnd.openxmlformats-package.relationships+xml"/>'
                                   '<Override PartName="/xl/workbook.xml" ContentType="%ssheet.main+xml"/>'
                                   '<Override PartName="/xl/worksheets/sheet1.xml" ContentType="%sworksheet+xml"/>'
                                   '<Override PartName="/xl/worksheets/sheet2.xml" ContentType="%sworksheet+xml"/>'
                                   '</Types>' % (pkg, main, main, main),
            "_rels/.rels": relations([("officeDocument", "xl/workbook.xml")]),
            "xl/_rels/workbook.xml.rels": relations([("worksheet", "worksheets/sheet1.xml"),
                                                     ("worksheet", "worksheets/sheet2.xml")]),
            "xl/workbook.xml": '<workbook %s xmlns:r="%s"><sheets><sheet name="csi" sheetId="1" r:id="rId1"/>'
                               '<sheet name="meta" sheetId="2" r:id="rId2"/></sheets></workbook>' % (ns, rel),
            "xl/worksheets/sheet1.xml": sheet([head] + body),
            "xl/worksheets/sheet2.xml": sheet([["rows", 3]]),
        }
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "b.xlsx")
            with zipfile.ZipFile(path, "w") as z:
                for name, text in files.items():
                    z.writestr(name, '<?xml version="1.0" encoding="UTF-8"?>' + text)
            self.check(path)


if __name__ == "__main__":
    unittest.main()
