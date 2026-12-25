"""Board clocks: slots of a 10 ms grid, fill rate, delay estimators and clock steps."""
import numpy as np

PERIOD = 10          # ms between two frames of one node
ESTIMATORS = {"median": 0.5, "min": 0.0, "p1": 0.01, "p5": 0.05}   # quantile of arrival minus board time

# a clock step: the board-time interval is off by MIN_INTERVAL_MS or more, and the median delay of the SIDE frames
# before and after changes by the same size with the opposite sign (within TOLERANCE_MS), by at least MIN_SHIFT_MS
MIN_INTERVAL_MS, MIN_SHIFT_MS, TOLERANCE_MS, SIDE = 4, 3, 2.5, 500


def slot_index(t, t0, rule="half_up"):
    """Slot number on a 10 ms grid that starts at t0.

    "half_up" is (t - t0 + 5) // 10. "round" is np.round((t - t0) / 10), which rounds .5 to the even number: a node
    whose frames lie exactly between two slots then puts two frames into every other slot.
    """
    x = np.asarray(t, float) - t0
    return (np.round(x / PERIOD) if rule == "round" else np.floor((x + PERIOD / 2) / PERIOD)).astype("int64")


def fill_rates(t, node, rule="half_up"):
    """Share of 10 ms slots that hold a frame, in percent: ({node: fill}, all nodes at once, number of slots)."""
    t = np.asarray(t, float)
    i = slot_index(t, t.min(), rule)
    n = int(i.max()) + 1
    rates, every = {}, np.ones(n, bool)
    for k in np.unique(node):
        has = np.zeros(n, bool)
        has[i[node == k]] = True
        rates[int(k)] = has.mean() * 100
        every &= has
    return rates, every.mean() * 100, n


def find_steps(board_ms, delay):
    """Clock steps of one node, frames in arrival order.

    Returns (steps, candidates, at_edge): steps is a list of (index of the first frame after the step, change of the
    board clock in ms, change of the median delay in ms); candidates counts the odd intervals, at_edge those with
    fewer than SIDE frames on one side, which cannot be checked.
    """
    interval = np.r_[PERIOD, np.diff(np.asarray(board_ms))]
    delay = np.asarray(delay, float)
    odd = np.where(np.abs(interval - PERIOD) >= MIN_INTERVAL_MS)[0]
    steps, edge = [], 0
    for i in odd:
        if i < SIDE or i > len(delay) - SIDE:
            edge += 1
            continue
        shift = np.median(delay[i:i + SIDE]) - np.median(delay[i - SIDE:i])
        size = float(interval[i] - PERIOD)
        if abs(shift + size) <= TOLERANCE_MS and abs(shift) >= MIN_SHIFT_MS:
            steps.append((int(i), size, float(shift)))
    return steps, len(odd), edge


def correct_steps(delay, steps):
    """Delay with every step taken out: frames after a step get the size of the step added."""
    out = np.array(delay, float)
    for i, size, _ in steps:
        out[i:] += size
    return out
