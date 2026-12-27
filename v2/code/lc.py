"""Light curves for v2: download, L1 to L4 (RULES_V2.md, "Systematics and flattening").

The TESS-SPOC files are the same as v1's and share its cache (`data/ffi`). v1 functions are
imported from the frozen v1 modules, unchanged.
"""
import os
import sys
import warnings

import numpy as np
from astropy.io import fits

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # the repository's main folder
if ROOT not in sys.path:  # last, so a code/ module wins over a v1 file of the same name (run.py)
    sys.path.append(ROOT)
import ffi as v1ffi  # noqa: E402  (frozen v1)
import lib as v1  # noqa: E402  (frozen v1)
import lightkurve as lk  # noqa: E402
from lightkurve.correctors import DesignMatrix, RegressionCorrector  # noqa: E402
from wotan import flatten as wflatten  # noqa: E402

import net  # noqa: E402

warnings.filterwarnings("ignore")

TPF_DIR = os.environ.get("V2_TPF_DIR") or os.path.join(ROOT, "data", "ffi_tpf")
TPF_URI = ("mast:HLSP/tess-spoc/s{s:04d}/target/{a}/{b}/{c}/{d}/"
           "hlsp_tess-spoc_tess_phot_{tid}-s{s:04d}_tess_v1_tp.fits")
DUMP_BIT = 32  # QUALITY bit of a momentum dump (reaction wheel desaturation)
DUMP_GROUP_D = 0.1  # flagged cadences closer than this belong to one dump
EXP_TAU_D = (0.1, 0.3, 1.0)  # L2 exponentials at the orbit start
WINDOW_MIN_D = 0.5  # L3 floor
BREAK_TOL_D = 0.5  # L3 break_tolerance
P_MIN, P_MAX = 0.5, 40.0  # Data: shortest and longest period (and a third of the span)


# ------------------------------------------------------------------- files

def _uri(template, tic, s):
    tid = f"{tic:016d}"
    return template.format(s=s, a=tid[0:4], b=tid[4:8], c=tid[8:12], d=tid[12:16], tid=tid)


def lc_file(tic, s):
    """The TESS-SPOC light-curve file of one sector, downloaded once (same path as v1)."""
    return net.fetch_file("mast", v1ffi.LC_URL + _uri(v1ffi.LC_URI, tic, s), v1ffi.lc_path(tic, s))


def tpf_file(tic, s):
    """The TESS-SPOC target pixel file of one sector, downloaded once."""
    dest = os.path.join(TPF_DIR, f"s{s:04d}", f"tess-spoc_{tic}_s{s:04d}_tp.fits")
    return net.fetch_file("mast", v1ffi.LC_URL + _uri(TPF_URI, tic, s), dest)


def dump_times(path):
    """Mid-times of the momentum dumps flagged in QUALITY bit 32, from the raw file."""
    d = fits.getdata(path, 1)
    t, q = np.asarray(d["TIME"], float), np.asarray(d["QUALITY"], int)
    t = t[((q & DUMP_BIT) > 0) & np.isfinite(t)]
    if not len(t):
        return np.array([])
    groups = np.split(np.sort(t), np.flatnonzero(np.diff(np.sort(t)) > DUMP_GROUP_D) + 1)
    return np.array([g.mean() for g in groups])


class BadSector(ValueError):
    """A sector that L1 cannot use: its flux median is zero or less (RULES_V2.md change 10)."""


def read_sector(tic, s, flux_column="pdcsap_flux"):
    """L1: v1 cleaning with the default quality mask, and 0.5 d removed at each segment end.
    Returns the light curve and the dump times of the sector."""
    path = lc_file(tic, s)
    lc = lk.read(path, quality_bitmask="default", flux_column=flux_column)
    med = float(np.nanmedian(np.asarray(lc.flux.value, float)))
    if not med > 0:  # L1 divides by the median, which would flip the light curve (change 10)
        raise BadSector(f"sector {s}: {flux_column.upper()} median {med:.1f} is zero or less")
    lc = v1.mask_orbit_edges(v1.clean(lc))
    lc.meta["SECTOR"] = s
    return lc, dump_times(path)


def load_star(tic, run, hold):
    """The star dict that v1's measuring functions read, built with L1, plus dump times."""
    lcs, dumps = {}, {}
    for s in run + [hold]:
        lcs[s], dumps[s] = read_sector(tic, s)
    meta = {k: lcs[run[0]].meta.get(k) for k in
            ["TEFF", "LOGG", "RADIUS", "TESSMAG", "CROWDSAP", "RA_OBJ", "DEC_OBJ", "PMRA", "PMDEC"]}
    return {"tic": int(tic), "search_sectors": run, "holdout_sector": hold, "meta": meta,
            "search": [lcs[s] for s in run], "holdout": lcs[hold],
            "dumps": {s: dumps[s] for s in run + [hold]}}


# ------------------------------------------------------------------- L2

ORBIT_TIMES = os.path.join(ROOT, "data", "catalogs", "tess_orbit_times_2026-12-19.csv")
ORBIT_TABLE_FROM = 56  # sectors also split at the table's orbit change (before 56: gap rule only)
_ORBIT_SPLIT = {}


def orbit_split(sector):
    """TJD of the orbit change of a sector: the middle of the gap between the end of its first
    orbit and the start of its second in the TESS orbit times table (tess.mit.edu, read
    2026-12-19; times in UTC, taken to TDB, with no barycentric correction, under 0.006 d)."""
    if not _ORBIT_SPLIT:
        import csv
        from astropy.time import Time
        rows = [r for r in csv.reader(open(ORBIT_TIMES)) if r and r[0].isdigit()]
        tjd = lambda x: float(Time(x, scale="utc").tdb.jd) - 2457000.0  # noqa: E731
        for s in {int(r[0]) for r in rows}:
            rs = [r for r in rows if int(r[0]) == s]
            orbs = sorted({int(r[1]) for r in rs})
            if len(orbs) == 2:
                end1 = max(tjd(r[3]) for r in rs if int(r[1]) == orbs[0])
                start2 = min(tjd(r[2]) for r in rs if int(r[1]) == orbs[1])
                _ORBIT_SPLIT[s] = 0.5 * (end1 + start2)
    if sector not in _ORBIT_SPLIT:
        raise ValueError(f"sector {sector} has no two orbits in {os.path.basename(ORBIT_TIMES)}")
    return _ORBIT_SPLIT[sector]


def orbits(t, sector):
    """Index arrays of the pieces L2 fits on its own. Every sector is split at its largest gap
    when that gap is over 0.5 d (the old rule, kept). From sector 56 it is also split at the
    orbit change of the TESS orbit times table, since there the orbit gap is as short as the
    mid-orbit downlink gaps."""
    if len(t) < 2:
        return [np.arange(len(t))]
    cuts = set()  # index of the first cadence of each new piece
    g = np.diff(t)
    i = int(np.argmax(g))
    if g[i] > v1.EDGE_GAP:
        cuts.add(i + 1)
    if sector >= ORBIT_TABLE_FROM:
        k = int(np.searchsorted(t, orbit_split(sector)))
        if 0 < k < len(t):
            cuts.add(k)
    return [p for p in np.split(np.arange(len(t)), sorted(cuts)) if len(p)]


def orbit_design(t, dumps):
    """L2 regressors of one orbit: an offset, a step at each momentum dump inside the orbit, and
    decaying exponentials at the orbit start. Columns that are constant or empty in this orbit
    are dropped, since they repeat the offset."""
    t_start = t.min() - v1.EDGE_D  # the orbit's first cadence, before L1 removed 0.5 d
    cols = {"offset": np.ones(len(t))}
    for k, td in enumerate(dumps):
        if t.min() < td < t.max():
            cols[f"dump{k}"] = (t > td).astype(float)
    for tau in EXP_TAU_D:
        cols[f"exp{tau}"] = np.exp(-(t - t_start) / tau)
    keep = {k: v for k, v in cols.items() if k == "offset" or np.ptp(v) > 1e-6}
    return DesignMatrix(keep, name="orbit")


def independent(dm, use):
    """Keep the regressors in order, dropping any column that adds no rank on the cadences of the
    fit (two dumps with no data between them give equal step columns). The model stays the L2
    model without exact repeats."""
    X = dm.X[use]
    keep = []
    for k in range(X.shape[1]):
        cols = keep + [k]
        if np.linalg.matrix_rank(X[:, cols], tol=1e-8 * np.sqrt(len(X))) == len(cols):
            keep.append(k)
    names = [dm.columns[k] for k in keep]
    return DesignMatrix(dm.df[names], name="orbit")


class TooFewPoints(np.linalg.LinAlgError):
    """The masks leave too few points to correct or flatten the light curve.
    A LinAlgError, so code outside the search that met the L2 error before still meets it."""


def correct_sector(lc, dumps, mask=None):
    """L2 for one sector: fit each orbit with RegressionCorrector, with `mask` (True = in
    transit) left out of the fit, and divide the flux by the model."""
    t = np.asarray(lc.time.value, float)
    f = v1.vals(lc.flux)
    e = v1.vals(lc.flux_err)
    model = np.full(len(t), np.nan)
    for idx in orbits(t, lc.meta["SECTOR"]):
        if len(idx) < 50:
            model[idx] = np.nanmedian(f[idx])
            continue
        sub = lc[idx]
        use = np.ones(len(idx), bool) if mask is None else ~mask[idx]
        dm = independent(orbit_design(t[idx], dumps), use)
        rc = RegressionCorrector(sub)
        try:
            rc.correct(dm, cadence_mask=use, sigma=5, niters=5)
        except np.linalg.LinAlgError as e:  # the masks leave the regression too few points
            raise TooFewPoints(*e.args) from e
        model[idx] = rc.dmc.X.dot(rc.coefficients)
    out = lc.copy()
    out.flux = (f / model) * lc.flux.unit
    out.flux_err = (e / model) * lc.flux_err.unit
    return out[np.isfinite(model) & (model > 0)]


# ------------------------------------------------------------------- L3, L4

def p_max(t):
    return min(P_MAX, (t.max() - t.min()) / 3)


PROT_FAST_D = 1.5  # RULES_V2.md change 3: a rotation under this gets a shorter L3 window
PROT_RANGE_D = (0.1, 15.0)  # Lomb-Scargle periods searched for the rotation
PROT_FAP = 1e-3  # the peak counts as a rotation when its false-alarm probability is under this
PROT_N_FREQ = 100000
PROT_EDGE = 0.01  # RULES_V2.md change 11: a peak within 1% of either end of the range is no rotation
PROT_WINDOW_MIN_D = 0.1  # RULES_V2.md change 3: a fast rotator's window is at least this


PROT_BOX_TREND_D = 0.5  # RULES_V2.md change 12: the box search's detrending window
PROT_BOX_BIN_D = 10 / 1440  # its bins
PROT_BOX_PMIN_D = 0.5  # its shortest period; the longest is the star's longest period searched
PROT_BOX_N_PERIODS = 30000  # its periods, even in frequency
PROT_BOX_DURATIONS_D = np.array([1, 2, 3, 5]) / 24  # its durations


def ls_peak(lcs):
    """The Lomb-Scargle peak of light curves, each sector divided by its median, over 0.1 to 15 d
    (astropy, false-alarm probability by Baluev 2008): (P_rot or None, false-alarm probability,
    peak, edge). P_rot is None when the false-alarm probability is 1e-3 or more, or when the peak
    lies within 1% of either end of the range (change 11)."""
    from astropy.timeseries import LombScargle
    t = np.concatenate([np.asarray(x.time.value, float) for x in lcs])
    f = np.concatenate([v1.vals(x.flux) / np.nanmedian(v1.vals(x.flux)) for x in lcs])
    ok = np.isfinite(t) & np.isfinite(f)
    fmax = 1 / PROT_RANGE_D[0]
    freq = np.linspace(1 / PROT_RANGE_D[1], fmax, PROT_N_FREQ)
    ls = LombScargle(t[ok], f[ok])
    p = ls.power(freq)
    i = int(np.argmax(p))
    fap = float(ls.false_alarm_probability(p[i], maximum_frequency=fmax))
    peak = float(1 / freq[i])
    edge = any(abs(peak - e) <= PROT_EDGE * e for e in PROT_RANGE_D)
    return (peak if fap < PROT_FAP and not edge else None), fap, peak, edge


def prot_box(lcs):
    """RULES_V2.md change 12: one quick box search for the strongest transit-like dip, before
    P_rot is measured. Each sector divided by its median, minus a wotan biweight trend of 0.5 d,
    binned to 10 min; astropy BoxLeastSquares with the SNR objective, 30,000 periods from 0.5 d to
    the longest period searched, durations 1, 2, 3 and 5 h. Returns its top signal (P, t0,
    duration, SNR, depth), or None when there is no period range to search. The binned points get
    one error, their robust scatter, so the power is the depth's SNR; a constant error does not
    change which signal is on top."""
    from astropy.timeseries import BoxLeastSquares
    ts, rs = [], []
    for x in lcs:
        t = np.asarray(x.time.value, float)
        f = v1.vals(x.flux) / np.nanmedian(v1.vals(x.flux))
        ok = np.isfinite(t) & np.isfinite(f)
        if not ok.any():
            continue
        ts.append(t[ok])
        rs.append(f[ok] - flatten_arrays(t[ok], f[ok], PROT_BOX_TREND_D))
    if not ts:
        return None
    t, r = np.concatenate(ts), np.concatenate(rs)
    ok = np.isfinite(r)
    t, r = t[ok], r[ok]
    pmax = p_max(np.concatenate([np.asarray(x.time.value, float) for x in lcs]))  # as search.analyse
    if pmax <= PROT_BOX_PMIN_D:
        return None
    edges = np.arange(t.min(), t.max() + PROT_BOX_BIN_D, PROT_BOX_BIN_D)
    k = np.digitize(t, edges)
    n = np.bincount(k, minlength=len(edges) + 1)
    s = np.bincount(k, weights=r, minlength=len(edges) + 1)
    c = np.bincount(k, weights=t, minlength=len(edges) + 1)
    m = n > 0
    periods = 1 / np.linspace(1 / pmax, 1 / PROT_BOX_PMIN_D, PROT_BOX_N_PERIODS)
    rb = s[m] / n[m]
    dy = 1.4826 * np.median(np.abs(rb - np.median(rb)))
    res = BoxLeastSquares(c[m] / n[m], rb, dy if dy > 0 else None).power(periods, PROT_BOX_DURATIONS_D,
                                                                          objective="snr")
    i = int(np.argmax(res.power))
    return {"P": float(res.period[i]), "t0": float(res.transit_time[i]), "duration": float(res.duration[i]),
            "snr": float(res.power[i]), "depth": float(res.depth[i])}


def without_transits(lcs, P, t0, dur):
    """The light curves with the in-transit points of one ephemeris left out (v1 mask scale)."""
    return [x[~v1.in_transit(np.asarray(x.time.value, float), P, t0, dur, scale=v1.mask_scale(P, dur))]
            for x in lcs]


def rotation(star):
    """P_rot (d), RULES_V2.md changes 8, 11 and 12: one box search (`prot_box`) finds the strongest
    transit-like dip of the L1 search light curves, its in-transit points are left out, and P_rot is
    the Lomb-Scargle peak of what is left (`ls_peak`). Measured once per star, on the light curves
    as loaded (before any injection or inversion), and kept in the star: the peak in
    `_prot_peak_d`, the edge test in `_prot_edge`, the box signal in `_prot_box`, and the light
    curves as loaded in `_prot_base` (for the recheck of change 13; a reference, not a copy)."""
    if "_prot" not in star:
        box = prot_box(star["search"])
        prot, fap, peak, edge = ls_peak(prot_lcs(star["search"], box))
        star["_prot"], star["_prot_fap"], star["_prot_peak_d"], star["_prot_edge"] = prot, fap, peak, edge
        star["_prot_box"], star["_prot_base"] = box, star["search"]
    return star["_prot"]


def prot_lcs(lcs, box):
    """The light curves P_rot is measured on: those given, less the box signal's transits."""
    return lcs if box is None else without_transits(lcs, box["P"], box["t0"], box["duration"])


def rotation_survives(star, P, t0, dur):
    """RULES_V2.md change 13, the recheck before a rotation mask: leave the signal's own in-transit
    points out of the light curves P_rot was measured on, measure again, and keep the mask only if
    the new P_rot passes the same false-alarm and edge tests and lies within 1% of the star's.
    Returns (survives, the new P_rot or None)."""
    prot = rotation(star)
    new, _, _, _ = ls_peak(without_transits(prot_lcs(star["_prot_base"], star["_prot_box"]), P, t0, dur))
    return bool(new is not None and abs(new - prot) <= 0.01 * prot), new


def window(star, pmax):
    """L3 window. A star with a rotation under 1.5 d (`rotation`) gets max(P_rot / 3, 0.1 d), and
    its search caps the transit duration at a third of it (`duration_cap`), RULES_V2.md change 3.
    Every other star: 3 times the longest central-transit T14 at the longest period searched,
    from TIC density (v1 default when missing), and at least 0.5 d. v1's `max_duration` is 1.5
    times the central-transit limit (v1 change 11), so the central T14 is it divided by 1.5."""
    prot = rotation(star)
    if prot is not None and prot < PROT_FAST_D:
        return max(prot / 3, PROT_WINDOW_MIN_D)
    rho = v1.tic_density(star["meta"]) or v1.RHO_DEFAULT
    return max(WINDOW_MIN_D, 3 * float(v1.max_duration(pmax, rho)) / 1.5)


def duration_cap(star):
    """The longest transit duration (d) a fast rotator's search keeps: a third of its window, so
    no kept transit is cut by the detrending. None for every other star (RULES_V2.md change 3)."""
    prot = rotation(star)
    if prot is None or prot >= PROT_FAST_D:
        return None
    return max(prot / 3, PROT_WINDOW_MIN_D) / 3


def flatten_arrays(t, f, win, mask=None):
    """L3 on arrays: wotan biweight, `mask` (True = in transit) left out of the trend."""
    _, trend = wflatten(t, f, method="biweight", window_length=win,
                        break_tolerance=BREAK_TOL_D, mask=mask, return_trend=True)
    return trend


def prepare(star, lcs=None, dumps=None, mask_fn=None, win=None, pmax=None):
    """L2 and L3 for a list of sectors. `mask_fn(t)` gives the in-transit mask, or None.
    Returns the stitched corrected light curve (before L3) and the flattened one."""
    lcs = star["search"] if lcs is None else lcs
    dumps = star["dumps"] if dumps is None else dumps
    corrected = []
    for lc in lcs:
        m = mask_fn(np.asarray(lc.time.value, float)) if mask_fn else None
        corrected.append(correct_sector(lc, dumps[lc.meta["SECTOR"]], m))
    raw = v1.stitch(corrected)
    t = np.asarray(raw.time.value, float)
    pmax = p_max(t) if pmax is None else pmax
    win = window(star, pmax) if win is None else win
    m = mask_fn(t) if mask_fn else None
    trend = flatten_arrays(t, v1.vals(raw.flux), win, m)
    flat = raw.copy()
    flat.flux = (v1.vals(raw.flux) / trend) * raw.flux.unit
    flat.flux_err = (v1.vals(raw.flux_err) / trend) * raw.flux_err.unit
    flat = flat[np.isfinite(trend)]
    return raw, flat


def binned(flat, keep=None):
    """L4: 10-minute bins of the flattened data, for the search only."""
    t = np.asarray(flat.time.value, float)
    f, e = v1.vals(flat.flux), v1.vals(flat.flux_err)
    ok = np.isfinite(f) & np.isfinite(e) & np.isfinite(t)
    if keep is not None:
        ok &= keep
    return v1.bin_arrays(t[ok], f[ok], e[ok])
