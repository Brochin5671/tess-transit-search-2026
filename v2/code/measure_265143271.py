"""Measures TIC 265143271 from the 3 x 3 TESS pixels centred on it, in sectors 66 and 67, and writes the folded light curve.

    uv run python v2/code/measure_265143271.py light_curve.csv

The pixels are in the target pixel files of its neighbour TIC 265143263, which are downloaded from MAST on first use.
The depths are lower limits, since the pixels also hold light from other stars.
"""
import csv
import os
import sys

import numpy as np
from scipy.optimize import least_squares

import lc
import lib as v1

FILES_OF, RA, DEC, SECTORS = 265143263, 297.561799, -81.071305, (66, 67)
P_SPOC, T_START, LENGTH = 0.78932, 3122.0244, 0.0453  # start values: SPOC's period, a dip time (BTJD), a dip length (d)
WINDOW, SIZE = 0.5, 1  # flattening window (d), and pixels on each side of the centre
OTHER = ((0.4, 1), (0.75, 1), (1.0, 1), (0.5, 0), (0.5, 2))  # other windows and sizes, for the errors
RNG = np.random.default_rng(20261225)


def raw(sector, size):
    tp = lc.lk.read(lc.tpf_file(FILES_OF, sector), quality_bitmask="default")
    t, cube = np.asarray(tp.time.value, float), np.asarray(tp.flux.value, float)
    i, j = [int(round(float(q))) for q in tp.wcs.world_to_pixel_values(RA, DEC)]
    y = np.nansum(cube[:, max(j - size, 0):j + size + 1, max(i - size, 0):i + size + 1], (1, 2))
    ok = np.isfinite(y) & (y > 0)
    return t[ok], y[ok]


def trapezoid(t, depth, length, slope):
    a, x = length / 2, np.abs(t)
    b = a * (1 - 2 * slope)
    return 1 - depth * np.clip((a - x) / max(a - b, 1e-6), 0, 1)


def dips(t, y, window):
    """One row for each dip: its number, depth and time. The shape is fitted to all dips together."""
    y = y / np.median(y)
    y = y / lc.flatten_arrays(t, y, window, v1.in_transit(t, P_SPOC, T_START, LENGTH, 2.2))
    ok = np.isfinite(y)
    t, y = t[ok], y[ok]
    n = np.round((t - T_START) / P_SPOC)
    z = t - T_START - n * P_SPOC
    w = np.abs(z) < 1.3 * LENGTH
    depth, length, shift, slope = least_squares(
        lambda p: trapezoid(z[w] - p[2], p[0], p[1], p[3]) - y[w], [0.04, LENGTH, 0, 0.3], loss="soft_l1", f_scale=0.003,
        bounds=([0, 0.3 * LENGTH, -0.3 * LENGTH, 0.02], [1, 2 * LENGTH, 0.3 * LENGTH, 0.5])).x
    rows = []
    for k in np.unique(n[w]):
        a = w & (n == k)
        if (np.abs(z[a] - shift) < length / 2).sum() < 0.8 * length / np.median(np.diff(t)):
            continue
        d, dt = least_squares(lambda p: trapezoid(z[a] - p[1], p[0], length, slope) - y[a], [depth, shift]).x
        rows.append([k, d, T_START + k * P_SPOC + dt])
    rows, keep = np.array(rows), np.ones(len(rows), bool)
    for odd in (0, 1):  # leave out dips far from the median depth
        a = rows[:, 0] % 2 == odd
        off = np.abs(rows[a, 1] - np.median(rows[a, 1]))
        keep[a] = off < 5 * 1.4826 * np.median(off)
    return rows[keep]


def solve(sectors, deep, k0):
    """Epoch of the deeper eclipse, period, both depths (%) and the place of the shallower eclipse in the orbit."""
    a = np.vstack(sectors)
    is_deep = a[:, 0] % 2 == deep
    n, at = (a[:, 0] - k0) / 2, a[:, 2]
    x = np.vstack([is_deep, ~is_deep, n]).T.astype(float)
    t_deep, t_shallow, period = np.linalg.lstsq(x, at - at.min(), rcond=None)[0]
    d = [np.mean([s[(s[:, 0] % 2 == deep) == want, 1].mean() for s in sectors]) * 100 for want in (True, False)]
    line = np.polyfit(n[is_deep], at[is_deep] - at.min(), 1)
    return np.array([line[1] + at.min(), period, *d, ((t_shallow - t_deep) / period + 0.5) % 1])


def period_alone(rows, k0):
    """Period from one sector: the weighted mean of the periods of the odd and the even dips."""
    p = []
    for odd in (0, 1):
        g = rows[rows[:, 0] % 2 == odd]
        fit, cov = np.polyfit((g[:, 0] - k0) / 2, g[:, 2] - g[0, 2], 1, cov=True)
        p.append((fit[0], cov[0, 0]))
    return sum(v / c for v, c in p) / sum(1 / c for _, c in p)


def main(out):
    data = {(s, r): raw(s, r) for s in SECTORS for r in (0, 1, 2)}
    get = lambda window, size: [dips(*data[s, size], window) for s in SECTORS]
    base = get(WINDOW, SIZE)
    a = np.vstack(base)
    deep = int(a[a[:, 0] % 2 == 1, 1].mean() > a[a[:, 0] % 2 == 0, 1].mean())
    k0 = np.floor(np.median(a[:, 0]))
    k0 += k0 % 2 != deep
    best = solve(base, deep, k0)
    boot = [solve([np.vstack([g[RNG.integers(0, len(g), len(g))] for g in (s[s[:, 0] % 2 == o] for o in (0, 1))]) for s in base],
                  deep, k0) for _ in range(5000)]
    low, high = np.percentile(boot, [16, 84], axis=0)
    # the other pixel sizes change the depths by the light they let in, so only the windows count there
    change = np.max([np.abs(solve(get(w, r), deep, k0) - best) * [1, 1, r == 1, r == 1, 1] for w, r in OTHER], axis=0)
    by_sector = [np.array([s[(s[:, 0] % 2 == deep) == want, 1].mean() * 100 for want in (True, False)]) for s in base]
    half = np.array([0, 0, *np.abs(by_sector[0] - by_sector[1]) / 2, 0])
    error = np.sqrt(((high - low) / 2) ** 2 + change ** 2 + half ** 2)
    single = [period_alone(s, k0) for s in base]
    error[1] = max(error[1], *np.abs(np.array(single) - best[1]))  # each sector alone gives a slightly longer period
    names = ("deeper eclipse (BTJD)", "period (d)", "deeper depth (%)", "shallower depth (%)", "place of the shallower one")
    for name, v, e in zip(names, best, error):
        print(f"{name}: {v:.6f} +- {e:.6f}")
    print("eclipses used:", int((a[:, 0] % 2 == deep).sum()), "deeper,", int((a[:, 0] % 2 != deep).sum()), "shallower")

    t0, period = round(best[0], 4), round(best[1], 6)
    ts, ys = [], []
    for s in SECTORS:
        t, y = data[s, SIZE]
        y = y / np.median(y)
        y = y / lc.flatten_arrays(t, y, WINDOW, v1.in_transit(t, period / 2, t0, 2.17 / 24, 2.2))
        ok = np.isfinite(y)
        ts.append(t[ok])
        ys.append(y[ok] * 100)
    t, y = np.concatenate(ts), np.concatenate(ys)
    phase = ((t - t0) / period + 0.25) % 1 - 0.25
    near = lambda c: np.arange(c - 0.06, c + 0.0601, 0.005)
    edges = np.unique(np.round(np.concatenate([np.arange(-0.25, -0.061, 0.015), near(0), np.arange(0.075, 0.435, 0.015), near(0.5),
                                               np.arange(0.575, 0.7501, 0.015), [0.75]]), 6))
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["part_of_orbit", "brightness_pct", "error_pct"])
        for lo, hi in zip(edges[:-1], edges[1:]):
            v = y[(phase >= lo) & (phase < hi)]
            if len(v) >= 5:
                spread = 1.4826 * np.median(np.abs(v - np.median(v)))
                w.writerow([f"{np.median(phase[(phase >= lo) & (phase < hi)]):.5f}", f"{np.median(v):.3f}",
                            f"{1.2533 * spread / len(v) ** 0.5:.3f}"])
    print("light curve:", os.path.abspath(out))


if __name__ == "__main__":
    main(sys.argv[1])
