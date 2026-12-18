"""Transit search and vetting, as RULES.md sets out.

Every measurement here uses the 2-minute PDCSAP data. Only the BLS and TLS searches use the
10-minute binned copy.
"""
import fcntl
import os
import pickle
import signal
import time
import warnings
from contextlib import contextmanager

import numpy as np
from scipy import optimize, stats

warnings.filterwarnings("ignore")
import lightkurve as lk  # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
LK_DIR = os.path.join(ROOT, "data", "lk")
SEARCH_DIR = os.path.join(ROOT, "data", "search_cache")
MAST_TIMEOUT = 120  # seconds for one MAST search or download
MAST_TRIES = 3
MAST_SLOTS = 4  # at most this many MAST calls at once, across all worker processes
DURATIONS_H = np.array([1, 1.5, 2, 3, 4, 5, 6, 8])
P_MIN, P_MAX = 0.5, 20.0
Q_MAX = 0.15  # longest transit as a fraction of the period (change 7)
ORBIT_P = 13.7  # TESS orbital period, days (change 16)
ORBIT_WIN = 0.07  # reject periods within this fraction of ORBIT_P or a multiple (D6)
EDGE_D = 0.5  # days removed at each end of a data segment (change 16)
EDGE_GAP = 0.5  # a gap longer than this, in days, ends a segment
# detection threshold; change 12 calibrates it on inverted light curves
SNR_MIN = float(os.environ.get("SNR_MIN", "7.1"))
WINDOW_FACTOR = 3.0  # detrending window over transit duration (change 10)
RHO_DEFAULT = 0.1 * 1.41  # g/cm3, a subgiant, when the TIC has no density (change 11)
TESS_PIX_ARCSEC = 21.0
G_CGS = 6.674e-8
RSUN_OVER_RJUP = 9.731


# --------------------------------------------------------------------------- data

def vals(q):
    """Plain float array from a lightkurve column, with masked entries as NaN."""
    v = getattr(q, "value", q)
    if hasattr(v, "filled"):
        v = v.filled(np.nan)
    elif hasattr(v, "unmasked"):
        v = np.where(v.mask, np.nan, v.unmasked)
    return np.asarray(v, dtype=float)


def sector_plan(sectors):
    """Search set: first run of consecutive sectors, at most 3. Hold-out: nearest later
    sector outside it, or else the nearest earlier one."""
    s = sorted(set(sectors))
    run = [s[0]]
    for x in s[1:]:
        if x == run[-1] + 1 and len(run) < 3:
            run.append(x)
        else:
            break
    rest = [x for x in s if x not in run]
    later = [x for x in rest if x > run[-1]]
    hold = later[0] if later else (max(rest) if rest else None)
    return run, hold


class MastTimeout(Exception):
    pass


def _alarm(signum, frame):
    raise MastTimeout(f"MAST call took over {MAST_TIMEOUT} s")


@contextmanager
def mast_slot():
    """Hold one of MAST_SLOTS lock files while talking to MAST, so that all workers together
    keep at most MAST_SLOTS calls open. The lock is released when the process ends, too."""
    d = os.path.join(ROOT, "data", ".mast_slots")
    os.makedirs(d, exist_ok=True)
    while True:
        for i in range(MAST_SLOTS):
            fh = open(os.path.join(d, f"slot{i}"), "w")
            try:
                fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                fh.close()
                continue
            try:
                yield
            finally:
                fcntl.flock(fh, fcntl.LOCK_UN)
                fh.close()
            return
        time.sleep(0.5)


def with_time_limit(fn, *args, **kwargs):
    """Run a MAST call with a hard wall-clock limit, enforced by SIGALRM, so a connection
    that never answers cannot hang a worker. Up to MAST_TRIES attempts."""
    last = None
    for _ in range(MAST_TRIES):
        old = signal.signal(signal.SIGALRM, _alarm)
        try:
            with mast_slot():  # the time limit starts once a slot is held
                signal.alarm(MAST_TIMEOUT)
                return fn(*args, **kwargs)
        except Exception as e:  # a timeout or a network error: try again
            last = e
        finally:
            signal.alarm(0)
            signal.signal(signal.SIGALRM, old)
    raise last


def search_spoc(tic):
    """The star's SPOC 2-minute light curves on MAST, cached on disk after the first search."""
    path = os.path.join(SEARCH_DIR, f"{tic}.pkl")
    if os.path.exists(path):
        with open(path, "rb") as fh:
            return pickle.load(fh)
    sr = with_time_limit(lk.search_lightcurve, f"TIC {tic}", mission="TESS", author="SPOC",
                         exptime=120)
    os.makedirs(SEARCH_DIR, exist_ok=True)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "wb") as fh:
        pickle.dump(sr, fh)
    os.replace(tmp, path)  # atomic, so a reader never sees half a file
    return sr


def download_lc(item):
    """Download one light curve. If the download fails, or the time limit stops it part-way,
    the file is deleted before the next try, so a cut-off file is never read as data."""
    t = item.table
    path = os.path.join(LK_DIR, "mastDownload", "TESS", str(t["obs_id"][0]),
                        str(t["productFilename"][0]))

    def fetch():
        try:
            return item.download(download_dir=LK_DIR, quality_bitmask="default")
        except BaseException:
            if os.path.exists(path):
                os.remove(path)
            raise
    return with_time_limit(fetch)


def load_star(tic):
    sr = search_spoc(tic)
    if len(sr) == 0:
        return None
    secs = [int(m.split()[-1]) for m in sr.table["mission"]]
    run, hold = sector_plan(secs)
    if hold is None:
        return None
    out = {"tic": int(tic), "search_sectors": run, "holdout_sector": hold}
    lcs = {}
    for i, s in enumerate(secs):
        if s in run or s == hold:
            if s in lcs:
                continue
            lc = download_lc(sr[i])
            lcs[s] = mask_orbit_edges(clean(lc))
    out["meta"] = {k: lcs[run[0]].meta.get(k) for k in
                   ["TEFF", "LOGG", "RADIUS", "TESSMAG", "CROWDSAP", "RA_OBJ", "DEC_OBJ"]}
    out["search"] = [lcs[s] for s in run]
    out["holdout"] = lcs[hold]
    return out


def mask_orbit_edges(lc):
    """Remove the data within EDGE_D days of the start and end of every segment, where TESS
    scattered-light ramps sit. A gap over EDGE_GAP days ends a segment (change 16)."""
    t = np.asarray(lc.time.value, float)
    cut = np.flatnonzero(np.diff(t) > EDGE_GAP)
    starts = np.r_[t[0], t[cut + 1]]
    ends = np.r_[t[cut], t[-1]]
    seg = np.searchsorted(starts, t, side="right") - 1
    keep = (t - starts[seg] >= EDGE_D) & (ends[seg] - t >= EDGE_D)
    return lc[keep]


def near_orbit(P):
    """True when P is within ORBIT_WIN of the TESS orbital period or a multiple of it (D6)."""
    k = max(round(P / ORBIT_P), 1)
    return abs(P / (k * ORBIT_P) - 1) < ORBIT_WIN


def clean(lc):
    lc = lc.remove_nans().normalize()
    # clip upward outliers only, so a dip is never clipped
    lc = lc.remove_outliers(sigma_lower=np.inf, sigma_upper=4)
    return lc


def trend_arrays(t, f, window, mask=None):
    """Robust biweight trend (wotan), window in days (change 10), on plain arrays."""
    from wotan import flatten as wflatten
    _, trend = wflatten(t, f, method="biweight", window_length=window, mask=mask,
                        return_trend=True)
    return trend


def flatten(lc, window, mask=None):
    """Detrended copy of a light curve. `mask` marks in-transit points to leave out of the
    trend fit. Points with no trend are dropped."""
    t = np.asarray(lc.time.value, float)
    f = vals(lc.flux)
    trend = trend_arrays(t, f, window, mask)
    out = lc.copy()
    out.flux = (f / trend) * lc.flux.unit
    out.flux_err = (vals(lc.flux_err) / trend) * lc.flux_err.unit
    return out[np.isfinite(trend)]


def stitch(lcs):
    return lk.LightCurveCollection(lcs).stitch(corrector_func=lambda x: x)


# ------------------------------------------------------------------- geometry

def phase_time(t, P, t0):
    """Time from the nearest transit centre."""
    return (t - t0 + 0.5 * P) % P - 0.5 * P


def mask_scale(P, dur, want=2.0):
    """Mask `want` times the duration, but never more than half the orbit."""
    return min(want, 0.5 * P / dur)


def epoch_index(t, P, t0):
    return np.round((t - t0) / P).astype(int)


class PhaseIndex:
    """Points sorted once by orbital phase, so that each box along the orbit is found by
    binary search, not by a scan of every point. `box` returns exactly the points that
    `in_transit` would, in time order."""

    def __init__(self, t, P, t0):
        self.t, self.P, self.t0 = t, P, t0
        x = (t - t0) % P
        self.order = np.argsort(x, kind="stable")
        self.xs = x[self.order]

    def box(self, center, dur):
        P = self.P
        half = 0.5 * dur + 1e-6  # a margin for rounding; the exact test follows
        if 2 * half >= P:
            return np.flatnonzero(in_transit(self.t, P, self.t0 + center, dur))
        c = center % P
        lo, hi = c - half, c + half
        segs = [(max(lo, 0.0), min(hi, P))]
        if lo < 0:
            segs.append((lo + P, P))
        if hi > P:
            segs.append((0.0, hi - P))
        cand = np.sort(np.concatenate([
            self.order[np.searchsorted(self.xs, a, "left"):np.searchsorted(self.xs, b, "right")]
            for a, b in segs]))
        keep = np.abs(phase_time(self.t[cand], P, self.t0 + center)) < 0.5 * dur
        return cand[keep]


def in_transit(t, P, t0, dur, scale=1.0):
    return np.abs(phase_time(t, P, t0)) < 0.5 * dur * scale


# ------------------------------------------------------------------- noise

def noise_model(t, f, oot, dur):
    """White and red noise of out-of-transit data, after Pont et al. 2006.

    Returns sigma_w (per point), sigma_r (per transit duration), and beta, the ratio of the
    binned scatter to the white-noise expectation."""
    if oot.sum() < 100:
        return np.inf, np.inf, np.nan
    r = f[oot] - np.median(f[oot])
    keep = np.abs(r) < 5 * np.std(r)
    r, tt = r[keep], t[oot][keep]
    sw = np.std(r)
    edges = np.arange(tt.min(), tt.max() + dur, dur)
    idx = np.digitize(tt, edges)
    cnt = np.bincount(idx)
    sm = np.bincount(idx, weights=r)
    cad = np.median(np.diff(tt))
    n_exp = dur / cad
    good = cnt >= 0.8 * n_exp
    if good.sum() < 10:
        return sw, 0.0, 1.0
    means = sm[good] / cnt[good]
    n = np.median(cnt[good])
    sbin = np.std(means)
    sr2 = max(sbin ** 2 - sw ** 2 / n, 0.0)
    beta = sbin / (sw / np.sqrt(n))
    return sw, np.sqrt(sr2), beta


def depth_err(sw, sr, n_in, n_tr):
    return np.sqrt(sw ** 2 / max(n_in, 1) + sr ** 2 / max(n_tr, 1))


# ------------------------------------------------------------------- search

def bin_arrays(t, f, e, minutes=10):
    """Mean flux in fixed 10-minute bins, on plain arrays; empty bins dropped."""
    idx = np.floor((t - t[0]) / (minutes / 1440.0)).astype(int)
    n = np.bincount(idx)
    ok = n > 0
    tb = np.bincount(idx, t)[ok] / n[ok]
    fb = np.bincount(idx, f)[ok] / n[ok]
    eb = np.sqrt(np.bincount(idx, e * e)[ok]) / n[ok]
    return tb, fb, eb


def max_duration(P, rho):
    """1.5 times the longest central transit at period P for stellar density rho (g/cm3),
    with Rp/R* = 0.2 (change 11)."""
    aR = (G_CGS * rho * (P * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)
    return 1.5 * (P / np.pi) * np.arcsin(np.minimum(1.2 / aR, 1.0))


def bls_search(raw, pmax, found_mask, rho, cache):
    """BLS one duration at a time. Each duration has its own detrending, window
    3 times the duration (change 10), and its own period grid (change 14). A duration is
    allowed only up to Q_MAX of the period (change 7) and 1.5 times the physical limit
    (change 11)."""
    from astropy.timeseries import BoxLeastSquares
    t = np.asarray(raw.time.value, float)
    span = t.max() - t.min()
    dmin = DURATIONS_H.min() / 24
    fmin, fmax = 1 / pmax, 1 / P_MIN

    def grid(d):
        # frequency step: a shift of at most a third of the duration over the span
        return np.arange(fmin, fmax, max(d / 3 / (span * pmax), (fmax - fmin) / 400000))

    fine = grid(dmin)  # the power envelope for the SDE and the figure lives on this grid
    env = np.full(len(fine), -np.inf)
    best = (-np.inf, None, None, None)
    for d in DURATIONS_H / 24:
        fr = grid(d)
        period = 1 / fr
        ok = d <= np.maximum(np.minimum(Q_MAX * period, max_duration(period, rho)), dmin)
        if not ok.any():
            continue
        # the detrended data for this duration do not change between passes: cache them
        if d not in cache:
            f = vals(raw.flux)
            trend = trend_arrays(t, f, WINDOW_FACTOR * d)
            cache[d] = (f / trend, vals(raw.flux_err) / trend)
        fd, ed = cache[d]
        keep = ~found_mask & np.isfinite(fd)
        tb, fb, eb = bin_arrays(t[keep], fd[keep], ed[keep])
        dy = eb if np.isfinite(eb).all() else None
        pg = BoxLeastSquares(tb, fb, dy).power(period[ok], d)
        pw = np.asarray(pg.power, float)
        i = int(np.argmax(pw))
        if pw[i] > best[0]:
            best = (pw[i], float(period[ok][i]), float(np.asarray(pg.transit_time)[i]), float(d))
        env = np.maximum(env, np.interp(fine, fr[ok], pw, left=-np.inf, right=-np.inf))
    good = np.isfinite(env)
    env, period = env[good], 1 / fine[good]
    return {"period": period, "power": env, "P": best[1], "t0": best[2], "dur": best[3],
            "sde": float((best[0] - np.median(env)) / np.std(env))}


def tls_search(t, f, e, pmax):
    from transitleastsquares import transitleastsquares
    m = transitleastsquares(*bin_arrays(t, f, e))
    r = m.power(period_min=P_MIN, period_max=pmax, use_threads=1,
                show_progress_bar=False, verbose=False)
    return {"period": float(r.period), "T0": float(r.T0), "duration": float(r.duration),
            "SDE": float(r.SDE), "snr": float(r.snr), "depth": float(1 - r.depth)}


def period_match(p, ref, tol=0.005, factors=(1, 2, 0.5)):
    for k in factors:
        if abs(p / (ref * k) - 1) < tol:
            return k
    return None


# ------------------------------------------------------------------- measurements

def box_depths(t, f, P, t0, dur):
    """Per-transit box depths and point counts."""
    it = in_transit(t, P, t0, dur)
    ep = epoch_index(t[it], P, t0)
    eps = np.unique(ep)
    d = np.array([1 - np.mean(f[it][ep == e]) for e in eps])
    n = np.array([(ep == e).sum() for e in eps])
    return eps, d, n


def null_test(t, f, mask_real, P, dur, n_in_real):
    """Box depths at many other periods and phases, with the real transits masked."""
    tt, ff = t[~mask_real], 1 - f[~mask_real]
    depths = [np.array([])]
    if len(tt) < 100:
        # change 9: too little data left to measure the noise
        return depths[0], 0.0, np.inf
    for k in range(-15, 16):
        Pk = P * (1 + 0.0137 * k)
        for off in (0.0, 0.5):
            ph = ((tt - tt.min()) / Pk) % 1 * Pk
            idx = np.floor(ph / dur + off).astype(int)
            cnt = np.bincount(idx)
            s = np.bincount(idx, weights=ff)
            ok = cnt >= 0.5 * n_in_real
            depths.append(s[ok] / cnt[ok])
    depths = np.concatenate(depths)
    if len(depths) < 20:
        # too few boxes to measure the noise: D3 cannot pass
        return depths, 0.0, np.inf
    med = np.median(depths)
    sig = 1.4826 * np.median(np.abs(depths - med))
    return depths, med, sig


def trapezoid(x, tc, depth, t14, frac):
    """Trapezoid transit. frac = ingress time over total duration, 0 to 0.5."""
    t12 = frac * t14
    a = np.abs(x - tc)
    y = np.ones_like(x)
    full = a <= 0.5 * t14 - t12
    edge = (a > 0.5 * t14 - t12) & (a < 0.5 * t14)
    y[full] = 1 - depth
    y[edge] = 1 - depth * (0.5 * t14 - a[edge]) / max(t12, 1e-6)
    return y


def fit_trapezoid(x, y, depth0, dur0):
    p0 = [0.0, max(depth0, 1e-5), dur0, 0.2]
    lo = [-0.5 * dur0, 0, 0.3 * dur0, 0.01]
    hi = [0.5 * dur0, 1, 3 * dur0, 0.5]
    try:
        r = optimize.least_squares(lambda p: trapezoid(x, *p) - y, p0, bounds=(lo, hi))
        return dict(zip(["tc", "depth", "t14", "frac"], map(float, r.x)))
    except Exception:
        return None


def local_shift(t, v, P, t0, dur, eps):
    """In-transit minus local out-of-transit mean of `v`, per transit, with its error."""
    out = []
    for e in eps:
        tc = t0 + e * P
        a = np.abs(t - tc)
        ins = a < 0.5 * dur
        oot = (a > dur) & (a < 3 * dur)
        vi, vo = v[ins], v[oot]
        vi, vo = vi[np.isfinite(vi)], vo[np.isfinite(vo)]
        if len(vi) < 3 or len(vo) < 6:
            continue
        s = np.std(vo)
        out.append((np.mean(vi) - np.mean(vo), s * np.sqrt(1 / len(vi) + 1 / len(vo)), e))
    return out


def tic_density(meta):
    try:
        g = 10 ** float(meta["LOGG"])
        R = float(meta["RADIUS"]) * 6.957e10
        return 3 * g / (4 * np.pi * G_CGS * R)
    except (TypeError, ValueError, KeyError):
        return None


def transit_density(P, depth, t14, frac):
    T = t14
    TF = max(t14 * (1 - 2 * frac), 0.0)
    if depth <= 0 or T ** 2 - TF ** 2 <= 0:
        return None
    aR = (2 * P / np.pi) * depth ** 0.25 / np.sqrt(T ** 2 - TF ** 2)
    return 3 * np.pi / (G_CGS * (P * 86400) ** 2) * aR ** 3


# ------------------------------------------------------------------- ephemeris fit

def refine(t, f, P, t0, dur, others_mask, rho=RHO_DEFAULT):
    """Fit a trapezoid to all transits at once: period, epoch, depth, duration, ingress.

    The epoch moves to the transit nearest the middle of the data. Errors come from the fit
    covariance, multiplied by beta (at least 1) for correlated noise. Change 1 in RULES.md."""
    t0 = t0 + np.round((np.median(t) - t0) / P) * P
    w = in_transit(t, P, t0, dur, scale=mask_scale(P, dur, 3.0)) & ~others_mask & np.isfinite(f)
    x, y = t[w], f[w]
    it = in_transit(x, P, t0, dur)
    d0 = max(1 - np.mean(y[it]), 1e-5) if it.any() else 1e-5
    p0 = [P, t0, d0, dur, 0.2]
    lo = [P * 0.99, t0 - 0.5 * dur, 0.0, 0.3 * dur, 0.01]
    hi = [P * 1.01, t0 + 0.5 * dur, 1.0, min(2 * dur, Q_MAX * P, DURATIONS_H.max() / 24,
                                              max(max_duration(P, rho), dur)), 0.5]
    lo[3] = min(lo[3], 0.9 * hi[3])
    p0 = list(np.clip(p0, np.array(lo) + 1e-12, np.array(hi) - 1e-12))

    def resid(p):
        return trapezoid(phase_time(x, p[0], p[1]), 0.0, p[2], p[3], p[4]) - y
    try:
        r = optimize.least_squares(resid, p0, bounds=(lo, hi), x_scale="jac")
        J = r.jac
        s2 = np.sum(r.fun ** 2) / max(len(y) - 5, 1)
        cov = np.linalg.pinv(J.T @ J) * s2
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
    except Exception:
        return None
    P1, t01, d1, t141, fr1 = map(float, r.x)
    oot = ~in_transit(t, P1, t01, t141, scale=mask_scale(P1, t141, 3.0)) & ~others_mask
    _, _, beta = noise_model(t, f, oot, t141)
    k = max(beta, 1.0) if np.isfinite(beta) else 1.0
    P_err, t0_err = float(err[0] * k), float(err[1] * k)
    t14_err = float(err[3] * k)  # duration error, same covariance and beta; reported only
    # change 5: per-transit times, then a line; take the larger error
    tt, ok_f = t[~others_mask], f[~others_mask]
    cad = np.median(np.diff(t))
    eps, tcs = [], []
    for e in np.unique(epoch_index(tt[in_transit(tt, P1, t01, t141)], P1, t01)):
        tc0 = t01 + e * P1
        m = np.abs(tt - tc0) < 1.5 * t141
        if (np.abs(tt[m] - tc0) < 0.5 * t141).sum() < 0.5 * t141 / cad:
            continue
        try:
            q = optimize.least_squares(
                lambda p: trapezoid(tt[m] - p[0], 0.0, d1, t141, fr1) - ok_f[m], [tc0],
                bounds=([tc0 - 0.5 * t141], [tc0 + 0.5 * t141]))
            eps.append(e)
            tcs.append(float(q.x[0]))
        except Exception:
            continue
    ttv = None
    if len(eps) >= 3:
        A = np.vstack([np.ones(len(eps)), eps]).T
        coef, *_ = np.linalg.lstsq(A, np.array(tcs), rcond=None)
        res_t = np.array(tcs) - A @ coef
        s2t = np.sum(res_t ** 2) / (len(eps) - 2)
        ce = np.linalg.inv(A.T @ A) * s2t
        P_err = max(P_err, float(np.sqrt(ce[1, 1])))
        t0_err = max(t0_err, float(np.sqrt(ce[0, 0])))
        ttv = {"epochs": [int(x) for x in eps], "o_minus_c_min": (res_t * 1440).round(2).tolist()}
    return {"P": P1, "t0": t01, "depth": d1, "t14": t141, "frac": fr1,
            "P_err": P_err, "t0_err": t0_err, "t14_err": t14_err, "transit_times": ttv}


# ------------------------------------------------------------------- one signal

def measure_signal(star, lc_flat, P, t0, dur, others_mask):
    """All detection and vetting numbers for one signal on the masked-flattened data."""
    t, f = lc_flat.time.value, vals(lc_flat.flux)
    cad = np.median(np.diff(t))
    it = in_transit(t, P, t0, dur)
    near = in_transit(t, P, t0, dur, scale=mask_scale(P, dur, 3.0))
    oot = ~near & ~others_mask
    sw, sr, beta = noise_model(t, f, oot, dur)
    eps, d_i, n_i = box_depths(t[~others_mask], f[~others_mask], P, t0, dur)
    n_exp = dur / cad
    full = n_i >= 0.5 * n_exp
    n_in = int(n_i[full].sum())
    n_tr = int(full.sum())
    use = it & ~others_mask & np.isin(epoch_index(t, P, t0), eps[full])
    depth = float(1 - np.mean(f[use])) if use.any() else 0.0
    sd = depth_err(sw, sr, n_in, n_tr)
    res = {"period": P, "t0": t0, "duration": dur, "depth": depth, "depth_err": float(sd),
           "snr_red": float(depth / sd) if sd > 0 else 0.0, "sigma_w": float(sw),
           "sigma_r": float(sr), "beta": float(beta), "n_transits": n_tr, "n_in": n_in}

    # D3: noise at other times
    nd, nmed, nsig = null_test(t, f, near | others_mask, P, dur, n_in)
    res["null_median"], res["null_sigma"] = float(nmed), float(nsig)
    res["null_max"], res["null_n"] = (float(nd.max()) if len(nd) else np.inf), int(len(nd))
    res["snr_null"] = float((depth - nmed) / nsig) if nsig > 0 else 0.0
    res["_null_depths"] = nd

    # D3b: the same period at all other phases (change 8)
    tt_, ff_ = t[~others_mask], f[~others_mask]
    pidx = PhaseIndex(tt_, P, t0)
    same = []
    for off in np.arange(1.5 * dur, P - 1.5 * dur + 1e-9, 0.5 * dur):
        m = pidx.box(off, dur)
        if len(m) >= 0.5 * n_in:
            same.append(1 - np.mean(ff_[m]))
    same = np.array(same)
    res["same_n"] = int(len(same))
    if len(same) >= 6:
        res["snr_same"] = float((depth - np.median(same)) / np.std(same)) if np.std(same) > 0 else 0.0
    else:
        res["snr_same"] = None
    res["_same_depths"] = same

    # D4: single-transit dominance
    S = d_i[full] * n_i[full]
    res["max_share"] = float(S.max() / S.sum()) if S.sum() > 0 and n_tr else 1.0
    sig_i = np.sqrt(sw ** 2 / n_i[full] + sr ** 2)
    res["_per_transit"] = (eps[full], d_i[full], sig_i)
    if n_tr >= 2:
        w = 1 / sig_i ** 2
        mu = np.sum(w * d_i[full]) / w.sum()
        chi2 = float(np.sum(((d_i[full] - mu) / sig_i) ** 2))
        res["depth_chi2_p"] = float(stats.chi2.sf(chi2, n_tr - 1))
    else:
        res["depth_chi2_p"] = None

    # odd-even
    ep_all = epoch_index(t, P, t0)
    good_ep = np.isin(ep_all, eps[full])
    ef, df_ = eps[full], d_i[full]
    for name, par in (("odd", 1), ("even", 0)):
        m = use & good_ep & (ep_all % 2 == par)
        nt = len(np.unique(ep_all[m]))
        res[f"depth_{name}"] = float(1 - np.mean(f[m])) if m.any() else np.nan
        e_model = float(depth_err(sw, sr, m.sum(), nt))
        # change 4: the measured transit-to-transit scatter, when it is larger
        dp = df_[ef % 2 == par]
        e_emp = float(np.std(dp, ddof=1) / np.sqrt(len(dp))) if len(dp) >= 2 else 0.0
        res[f"depth_{name}_err"] = max(e_model, e_emp)
    res["oddeven_sigma"] = float(abs(res["depth_odd"] - res["depth_even"]) / np.hypot(
        res["depth_odd_err"], res["depth_even_err"])) if np.isfinite(res["depth_odd"]) and np.isfinite(res["depth_even"]) else None

    # secondary at phase 0.5, and the deepest dip at any other phase
    m2 = in_transit(t, P, t0 + 0.5 * P, dur) & ~others_mask
    nt2 = len(np.unique(epoch_index(t[m2], P, t0 + 0.5 * P)))
    sd2 = depth_err(sw, sr, m2.sum(), nt2)
    res["sec_depth"] = float(1 - np.mean(f[m2])) if m2.any() else np.nan
    res["sec_sigma"] = float(res["sec_depth"] / sd2) if m2.any() else None
    best = 0.0
    for ph in np.arange(0.1, 0.9001, 0.5 * dur / P):
        m3 = pidx.box(ph * P, dur)
        if len(m3) < 0.5 * n_in:
            continue
        nt3 = len(np.unique(epoch_index(tt_[m3], P, t0 + ph * P)))
        s3 = (1 - np.mean(ff_[m3])) / depth_err(sw, sr, len(m3), nt3)
        if s3 > best:
            best, res["anyphase_phase"] = s3, float(ph)
    res["anyphase_sigma"] = float(best)

    # shape: trapezoid fit on the fold
    x = phase_time(t, P, t0)
    w = (np.abs(x) < 1.5 * dur) & ~others_mask
    fit = fit_trapezoid(x[w], f[w], depth, dur)
    res["fit"] = fit
    R = star["meta"].get("RADIUS")
    if fit and R:
        res["rp_rjup"] = float(np.sqrt(fit["depth"]) * float(R) * RSUN_OVER_RJUP)
    else:
        res["rp_rjup"] = None
    rho_t = transit_density(P, fit["depth"], fit["t14"], fit["frac"]) if fit else None
    rho_s = tic_density(star["meta"])
    res["rho_transit"], res["rho_tic"] = rho_t, rho_s
    res["rho_ratio"] = float(rho_t / rho_s) if rho_t and rho_s else None

    # centroid and background, on the un-flattened search data
    raw = star["search_stitched"]
    rt = raw.time.value
    cen = {}
    for col in ("centroid_col", "centroid_row"):
        sh = local_shift(rt, vals(raw[col]), P, t0, dur, eps[full])
        if len(sh) >= 2:
            dv = np.array([s[0] for s in sh])
            ev = np.array([s[1] for s in sh])
            wv = 1 / ev ** 2
            mu = np.sum(wv * dv) / wv.sum()
            err = max(np.sqrt(1 / wv.sum()), np.std(dv) / np.sqrt(len(dv)))
            cen[col] = (float(mu), float(err))
    if len(cen) == 2:
        sc = np.hypot(cen["centroid_col"][0] / cen["centroid_col"][1],
                      cen["centroid_row"][0] / cen["centroid_row"][1])
        res["centroid_sigma"] = float(sc)
        res["centroid_shift_arcsec"] = float(TESS_PIX_ARCSEC * np.hypot(
            cen["centroid_col"][0], cen["centroid_row"][0]))
    else:
        res["centroid_sigma"] = None
    bk = local_shift(rt, vals(raw["sap_bkg"]), P, t0, dur, eps[full])
    res["bkg_max_sigma"] = float(max([b[0] / b[1] for b in bk])) if bk else None
    return res


def untestable_label(exp_snr, sig_t, dur):
    """The hold-out label that names which condition of change 6 fired."""
    why = []
    if exp_snr < 5:
        why.append("expected SNR below 5")
    if sig_t > 0.25 * dur:
        why.append("timing error above a quarter of the duration")
    return "untestable: " + " and ".join(why)


def prediction_test(star, P, t0, dur, res):
    """Measure the transit in the hold-out sector at the predicted times."""
    lc = star["holdout"]
    t = lc.time.value
    m = in_transit(t, P, t0, dur, scale=mask_scale(P, dur))
    fl = flatten(lc, WINDOW_FACTOR * dur, mask=m)
    t, f = fl.time.value, vals(fl.flux)
    cad = np.median(np.diff(t))
    it = in_transit(t, P, t0, dur)
    oot = ~in_transit(t, P, t0, dur, scale=mask_scale(P, dur, 3.0))
    sw, sr, _ = noise_model(t, f, oot, dur)
    eps, d_i, n_i = box_depths(t, f, P, t0, dur)
    full = n_i >= 0.5 * dur / cad
    n_tr, n_in = int(full.sum()), int(n_i[full].sum())
    out = {"holdout_transits": n_tr}
    if n_tr == 0:
        out["prediction"] = "untestable: no transit falls in the hold-out data"
        return out
    # timing error from the ephemeris fit (change 1); without a fit, call it untestable
    n_cyc = np.median(np.abs(eps[full]))
    if res.get("P_err") is not None:
        sig_t = float(np.hypot(res["t0_err"], n_cyc * res["P_err"]))
    else:
        sig_t = np.inf
    # change 6: the box may move within 3 timing-error sigma of the predicted time
    shift = 0.0
    if np.isfinite(sig_t) and sig_t <= 0.25 * dur:
        best = -np.inf
        for dt in np.arange(-3 * sig_t, 3 * sig_t + cad, cad):
            mm = in_transit(t, P, t0 + dt, dur)
            if mm.sum() >= 0.5 * n_in:
                dd = 1 - np.mean(f[mm])
                if dd > best:
                    best, shift = dd, float(dt)
    use = in_transit(t, P, t0 + shift, dur) & np.isin(epoch_index(t, P, t0 + shift), eps[full])
    dh = 1 - np.mean(f[use])
    sh = depth_err(sw, sr, n_in, n_tr)
    out["holdout_shift_d"] = shift
    exp_snr = res["depth"] / sh
    # 5% of the depth for sector-to-sector systematics (change 3)
    diff_err = np.sqrt(sh ** 2 + res["depth_err"] ** 2 + (0.05 * res["depth"]) ** 2)
    out.update({"holdout_depth": float(dh), "holdout_depth_err": float(sh),
                "holdout_expected_snr": float(exp_snr), "timing_err_d": float(sig_t),
                "holdout_snr": float(dh / sh),
                "holdout_diff_sigma": float(abs(dh - res["depth"]) / diff_err)})
    out["_holdout"] = (fl, P, t0, dur)
    if exp_snr < 5 or sig_t > 0.25 * dur:
        out["prediction"] = untestable_label(exp_snr, sig_t, dur)
    elif out["holdout_snr"] >= 3 and out["holdout_diff_sigma"] < 3:
        out["prediction"] = "pass"
    else:
        out["prediction"] = "fail"
    return out


# ------------------------------------------------------------------- decisions

def detection_verdict(r, thr=None):
    thr = SNR_MIN if thr is None else thr
    fails = []
    if r["n_transits"] < 3:
        fails.append("D1 fewer than 3 full transits")
    if r["snr_red"] < thr:
        fails.append(f"D2 red-noise SNR below {thr:.2f}")
    if r["snr_null"] < thr or r["depth"] <= r["null_max"]:
        fails.append("D3 dip not above the noise at other times")
    if r.get("snr_same") is not None and r["snr_same"] < thr:
        fails.append("D3b dip not above the same-period variation at other phases")
    if r["max_share"] > 0.5:
        fails.append("D4 one transit gives over half the signal")
    if near_orbit(r["period"]):
        fails.append("D6 period near the TESS orbital period or a multiple")
    return fails


def detection_stat(r):
    """The smallest of the three SNRs that D2, D3 and D3b compare with the threshold, or None
    when a rule that does not depend on the threshold fails (change 12)."""
    if (r["n_transits"] < 3 or r["max_share"] > 0.5 or r["depth"] <= r["null_max"]
            or near_orbit(r["period"])):
        return None
    vals_ = [r["snr_red"], r["snr_null"]] + ([r["snr_same"]] if r.get("snr_same") is not None else [])
    return min(vals_)


def rescore(r, thr):
    """Detection fails and outcome at threshold `thr`, from the stored numbers (change 12)."""
    fails = detection_verdict(r, thr)
    if r.get("tls") is not None and r.get("tls_match") is None:
        fails.append("D5 TLS finds a different period")
    r["detection_fails"] = fails
    if "vet_fails" in r:
        if fails:
            r["outcome"] = "rejected: " + "; ".join(fails)
        elif r["vet_fails"]:
            r["outcome"] = "rejected: " + "; ".join(r["vet_fails"])
        elif r.get("pipeline_conflict"):
            r["outcome"] = "rejected: " + r["pipeline"]
        else:
            r["outcome"] = "flagged" if r["flags"] else "candidate"
    return r


def vetting_verdict(r):
    fails, flags = [], []
    if r.get("oddeven_sigma") is not None and r["oddeven_sigma"] >= 3:
        fails.append(f"odd-even differ by {r['oddeven_sigma']:.1f} sigma")
    if r.get("sec_sigma") is not None and r["sec_sigma"] >= 3:
        if r["sec_depth"] >= 0.1 * r["depth"]:
            fails.append(f"secondary eclipse {r['sec_sigma']:.1f} sigma, {r['sec_depth']/r['depth']:.0%} of primary")
        else:
            flags.append(f"shallow secondary {r['sec_sigma']:.1f} sigma")
    if r.get("anyphase_sigma", 0) >= 5:
        flags.append(f"dip of {r['anyphase_sigma']:.1f} sigma at phase {r.get('anyphase_phase', 0):.2f}")
    if r.get("rp_rjup") is not None and r["rp_rjup"] > 2.0:
        fails.append(f"radius {r['rp_rjup']:.1f} Jupiter radii")
    if r.get("fit") and r["fit"]["frac"] > 0.4:
        flags.append("V shape")
    if r.get("centroid_sigma") is not None and r["centroid_sigma"] >= 3:
        flags.append(f"centroid shift {r['centroid_sigma']:.1f} sigma ({r['centroid_shift_arcsec']:.1f} arcsec)")
    if r.get("rho_ratio") is not None and not (0.2 <= r["rho_ratio"] <= 5):
        flags.append(f"stellar density ratio {r['rho_ratio']:.2f}")
    if r.get("bkg_max_sigma") is not None and r["bkg_max_sigma"] >= 5:
        flags.append(f"background rise {r['bkg_max_sigma']:.1f} sigma")
    if r.get("depth_chi2_p") is not None and r["depth_chi2_p"] < 1e-3:
        flags.append("per-transit depths disagree")
    p = r.get("prediction", "")
    if p == "fail":
        fails.append("hold-out sector does not show the predicted transit")
    elif p.startswith("untestable"):
        flags.append("prediction " + p)
    return fails, flags


def pipeline_check(tic, P, search_sectors, snr_single, tce, is_toi):
    """Compare with SPOC TCEs on the same star."""
    rows = tce[tce["ticid"] == tic]
    match = None
    for _, row in rows.iterrows():
        if period_match(P, row["tce_period"], tol=0.01, factors=(1, 2, 3, 0.5, 1 / 3)):
            match = row
            break
    out = {"spoc_tce_count": int(len(rows))}
    if match is not None:
        out["spoc_match"] = {k: float(match[k]) for k in
                             ["tce_period", "tce_model_snr", "tce_max_mult_ev",
                              "sector_first", "sector_last"]}
        out["pipeline"] = "matches a SPOC TCE" + ("" if is_toi else
                                                  ", not promoted to TOI: trust the pipeline")
        out["pipeline_conflict"] = not is_toi
        return out
    searched = rows[(rows["sector_first"] == rows["sector_last"])]["sector_first"].unique()
    out["spoc_tce_sectors"] = sorted(int(s) for s in searched)
    # single-sector SPOC search ran on every 2-minute sector, TCE or not
    if snr_single >= 10:
        out["pipeline"] = ("no SPOC TCE, though single-sector SNR is "
                           f"{snr_single:.1f}: trust the pipeline")
        out["pipeline_conflict"] = True
    else:
        out["pipeline"] = "no SPOC TCE; single-sector SNR below 10, so none expected"
        out["pipeline_conflict"] = False
    return out


# ------------------------------------------------------------------- one star

def fit_and_measure(star, lcs, t, P, t0, dur, found_mask):
    """Flatten with the BLS transit masked, fit the ephemeris, flatten again with the fitted
    transit masked, and measure."""
    raw = star["search_stitched"]
    rho = tic_density(star["meta"]) or RHO_DEFAULT

    def masked_flat(P, t0, dur):
        return flatten(raw, WINDOW_FACTOR * dur,
                       mask=in_transit(raw.time.value, P, t0, dur, scale=mask_scale(P, dur)))
    flat = masked_flat(P, t0, dur)
    fm = found_mask[np.isin(raw.time.value, flat.time.value)]
    fit = refine(flat.time.value, vals(flat.flux), P, t0, dur, fm, rho)
    if fit is not None:
        P, t0, dur = fit["P"], fit["t0"], fit["t14"]
        flat = masked_flat(P, t0, dur)
        fm = found_mask[np.isin(raw.time.value, flat.time.value)]
    res = measure_signal(star, flat, P, t0, dur, fm)
    res["ephemeris_fit"] = fit
    res["P_err"] = fit["P_err"] if fit else None
    res["t0_err"] = fit["t0_err"] if fit else None
    res["duration_err"] = fit["t14_err"] if fit else None
    tm = in_transit(t, P, t0, dur, scale=mask_scale(P, dur))
    return res, flat, tm


def analyse(star, flux_transform=None, inject=None, n_signals=3, run_tls=True, p_max=P_MAX):
    """Search one star. `flux_transform` (like inversion) and `inject` apply to the raw flux."""
    lcs = star["search"]
    if inject is not None or flux_transform is not None:
        new = []
        for lc in lcs:
            lc = lc.copy()
            if inject is not None:
                lc.flux = lc.flux * inject(lc.time.value)
            if flux_transform is not None:
                lc.flux = flux_transform(lc.flux)
            new.append(lc)
        lcs = new
    raw = stitch(lcs)
    star["search_stitched"] = raw
    t = raw.time.value
    span = t.max() - t.min()
    pmax = min(p_max, span / 3)
    rho = tic_density(star["meta"]) or RHO_DEFAULT
    found_mask = np.zeros(len(t), bool)
    signals = []
    cache = {}  # detrended flux per trial duration, for this call only
    for k in range(n_signals):
        if (~found_mask).sum() < 1000:
            break
        pg = bls_search(raw, pmax, found_mask, rho, cache)
        P, t0, dur, sde = pg["P"], pg["t0"], pg["dur"], pg["sde"]
        res, flat, tm = fit_and_measure(star, lcs, t, P, t0, dur, found_mask)
        # period doubling: one parity shows no transit (change 2)
        if res.get("oddeven_sigma") and res["oddeven_sigma"] >= 3:
            so = res["depth_odd"] / res["depth_odd_err"]
            se = res["depth_even"] / res["depth_even_err"]
            if min(so, se) < 3 <= max(so, se):
                t0d = res["t0"] + (res["period"] if so > se else 0.0)
                res2, flat2, tm2 = fit_and_measure(star, lcs, t, 2 * res["period"], t0d,
                                                   res["duration"], found_mask)
                res2["period_doubled_from"] = res["period"]
                res, flat, tm = res2, flat2, tm2
        res["bls_period"], res["bls_t0"], res["bls_duration"] = P, t0, dur
        P, t0, dur = res["period"], res["t0"], res["duration"]
        res["bls_sde"] = sde
        res["_pg"] = (pg["period"], pg["power"])
        res["_flat"] = flat
        res["detection_fails"] = detection_verdict(res)
        res.update(prediction_test(star, P, t0, dur, res))
        if run_tls and not res["detection_fails"]:
            fm = ~found_mask[np.isin(t, flat.time.value)]
            tl = tls_search(np.asarray(flat.time.value, float)[fm], vals(flat.flux)[fm],
                            vals(flat.flux_err)[fm], pmax)
            res["tls"] = tl
            res["tls_match"] = period_match(tl["period"], P)
            if res["tls_match"] is None:
                res["detection_fails"].append("D5 TLS finds a different period")
        signals.append(res)
        found_mask |= tm
    return signals
