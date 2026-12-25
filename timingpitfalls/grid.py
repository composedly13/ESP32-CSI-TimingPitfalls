"""Frames on the 10 ms grid, treatment of empty slots and correlation between nodes in 1 s windows."""
import numpy as np

WIN = 100            # slots in a 1 s window
MIN_SLOTS = 20       # fewer common slots than this: no correlation


def window_corr(a, b, mask=None):
    """Pearson correlation of each row of a with the same row of b, over the slots where mask is True."""
    m = np.ones(a.shape, bool) if mask is None else mask
    m = m.astype(a.dtype)
    n = m.sum(1)
    a, b = a * m, b * m
    ma, mb = a.sum(1) / n, b.sum(1) / n
    c = (a * b).sum(1) / n - ma * mb
    va, vb = (a * a).sum(1) / n - ma ** 2, (b * b).sum(1) / n - mb ** 2
    r = c / np.sqrt(va * vb)
    r[(n < MIN_SLOTS) | (va < 1e-9) | (vb < 1e-9)] = np.nan
    return r


def nearest_per_slot(x, i, y):
    """Where several frames fall into one slot, keep the one closest to the slot's centre. Returns (slots, values)."""
    o = np.lexsort((np.abs(x - i * 10), i))
    i, y = i[o], y[o]
    first = np.r_[True, i[1:] != i[:-1]]
    return i[first], y[first]


def fill_gaps(i, y, n):
    """Series of n slots from the values y at the slots i, with the empty slots filled in three ways."""
    zero = np.zeros(n)
    zero[i] = y
    present = np.zeros(n, bool)
    present[i] = True
    g = np.arange(n)
    hold = y[np.maximum(np.searchsorted(i, g, side="right") - 1, 0)]
    return {"zero": zero, "hold": hold, "linear": np.interp(g, i, y), "present": present}
