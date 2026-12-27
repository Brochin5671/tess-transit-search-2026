"""TLS search and detection for v2 (RULES_V2.md, "Search", "Detection rules", "Threshold").

D1 to D4 use v1's `lib.measure_signal` unchanged. D7 is new. The ephemeris fit is v1's
`lib.refine` with one change the rules make: no fixed cap in hours, only 1.5 times the
central-transit limit for TIC density, and for a fast rotator its duration cap (change 3).
"""
import numpy as np
from scipy import optimize
from transitleastsquares import transitleastsquares

import lc as L
from lc import v1

N_SIGNALS = 3
SAME_SOURCE_N = (1, 2, 3)  # RULES_V2.md change 3: P within 1% of n or 1/n times an earlier one
MAX_SEARCHES = 6  # searches in all, repeats included
OVERSAMPLING = 5
# TLS stellar ranges around the TIC values. Fixed before any block runs.
R_MARGIN = (0.67, 1.5)
M_MARGIN = (0.67, 1.5)
D7_PAD_D = 0.25
SNR_START = 7.1  # threshold of the IA run (Threshold, step 1)


# ------------------------------------------------------------------- star values

def star_rm(meta):
    """TIC radius and mass (solar units). Mass from log g and radius. None when missing."""
    try:
        R = float(meta["RADIUS"])
        g = 10 ** float(meta["LOGG"])
        M = g * (R * 6.957e10) ** 2 / v1.G_CGS / 1.989e33
        if np.isfinite(R) and np.isfinite(M) and R > 0 and M > 0:
            return R, M
    except (TypeError, ValueError, KeyError):
        pass
    return None, None


def duration_limit(P, star):
    """1.5 times the central-transit limit for TIC density (v1 change 11): v1 `max_duration`. For a
    fast rotator, the lower of that and its duration cap (RULES_V2.md change 3)."""
    rho = v1.tic_density(star["meta"]) or v1.RHO_DEFAULT
    lim = float(v1.max_duration(P, rho))
    cap = L.duration_cap(star)
    return lim if cap is None else min(lim, cap)


def tls_kwargs(star):
    R, M = star_rm(star["meta"])
    if R is None:
        return {}
    return dict(R_star=R, R_star_min=max(R * R_MARGIN[0], 0.1), R_star_max=R * R_MARGIN[1],
                M_star=M, M_star_min=max(M * M_MARGIN[0], 0.05), M_star_max=M * M_MARGIN[1])


def tls(tb, fb, eb, pmax, star, threads=1):
    """One TLS pass on 10-minute bins. TLS itself limits T14 to 0.12 of the period
    (`FRACTIONAL_TRANSIT_DURATION_MAX`), a fraction of the period, not a cap in hours."""
    r = transitleastsquares(tb, fb, eb).power(
        period_min=L.P_MIN, period_max=pmax, oversampling_factor=OVERSAMPLING,
        use_threads=threads, show_progress_bar=False, verbose=False, **tls_kwargs(star))
    return {"period": float(r.period), "T0": float(r.T0), "duration": float(r.duration),
            "SDE": float(r.SDE), "snr": float(r.snr), "depth": float(1 - r.depth)}


# ------------------------------------------------------------------- ephemeris fit

def refine(t, f, P, t0, dur, others_mask, star):
    """v1 `lib.refine` (change 1 and change 5 of RULES.md), with the duration bound of
    RULES_V2.md: at most 1.5 times the central-transit limit, and for a fast rotator at most
    its duration cap (`duration_limit`)."""
    limit = duration_limit(P, star)
    t0 = t0 + np.round((np.median(t) - t0) / P) * P
    w = v1.in_transit(t, P, t0, dur, scale=v1.mask_scale(P, dur, 3.0)) & ~others_mask & np.isfinite(f)
    x, y = t[w], f[w]
    it = v1.in_transit(x, P, t0, dur)
    d0 = max(1 - np.mean(y[it]), 1e-5) if it.any() else 1e-5
    hi_dur = min(2 * dur, limit) if dur <= limit else limit
    p0 = [P, t0, d0, min(dur, hi_dur), 0.2]
    lo = [P * 0.99, t0 - 0.5 * dur, 0.0, 0.3 * dur, 0.01]
    hi = [P * 1.01, t0 + 0.5 * dur, 1.0, hi_dur, 0.5]
    lo[3] = min(lo[3], 0.9 * hi[3])
    p0 = list(np.clip(p0, np.array(lo) + 1e-12, np.array(hi) - 1e-12))

    def resid(p):
        return v1.trapezoid(v1.phase_time(x, p[0], p[1]), 0.0, p[2], p[3], p[4]) - y
    try:
        r = optimize.least_squares(resid, p0, bounds=(lo, hi), x_scale="jac")
        J = r.jac
        s2 = np.sum(r.fun ** 2) / max(len(y) - 5, 1)
        err = np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J) * s2), 0, None))
    except Exception:
        return None
    P1, t01, d1, t141, fr1 = map(float, r.x)
    oot = ~v1.in_transit(t, P1, t01, t141, scale=v1.mask_scale(P1, t141, 3.0)) & ~others_mask
    _, _, beta = v1.noise_model(t, f, oot, t141)
    k = max(beta, 1.0) if np.isfinite(beta) else 1.0
    P_err, t0_err, t14_err = float(err[0] * k), float(err[1] * k), float(err[3] * k)
    tt, ok_f = t[~others_mask], f[~others_mask]
    cad = np.median(np.diff(t))
    eps, tcs = [], []
    for e in np.unique(v1.epoch_index(tt[v1.in_transit(tt, P1, t01, t141)], P1, t01)):
        tc0 = t01 + e * P1
        m = np.abs(tt - tc0) < 1.5 * t141
        if (np.abs(tt[m] - tc0) < 0.5 * t141).sum() < 0.5 * t141 / cad:
            continue
        try:
            q = optimize.least_squares(
                lambda p: v1.trapezoid(tt[m] - p[0], 0.0, d1, t141, fr1) - ok_f[m], [tc0],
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
        ce = np.linalg.inv(A.T @ A) * (np.sum(res_t ** 2) / (len(eps) - 2))
        P_err = max(P_err, float(np.sqrt(ce[1, 1])))
        t0_err = max(t0_err, float(np.sqrt(ce[0, 0])))
        ttv = {"epochs": [int(x) for x in eps], "o_minus_c_min": (res_t * 1440).round(2).tolist()}
    return {"P": P1, "t0": t01, "depth": d1, "t14": t141, "frac": fr1, "P_err": P_err,
            "t0_err": t0_err, "t14_err": t14_err, "transit_times": ttv}


# ------------------------------------------------------------------- D7

def segment_edges(t):
    """Start and end times of the data segments (a gap over 0.5 d ends a segment, as in L1)."""
    cut = np.flatnonzero(np.diff(t) > v1.EDGE_GAP)
    return np.r_[t[0], t[cut], t[cut + 1], t[-1]]


def d7(star, raw_t, P, t0, dur, epochs):
    """Share of the transits within T14/2 plus 0.25 d of a momentum dump or a segment edge."""
    if not len(epochs):
        return {"d7_near": 0, "d7_transits": 0, "d7_share": 0.0}
    marks = np.r_[np.concatenate([np.atleast_1d(star["dumps"][s]) for s in star["search_sectors"]]),
                  segment_edges(raw_t)]
    tc = t0 + np.asarray(epochs) * P
    near = np.array([np.min(np.abs(marks - c)) < 0.5 * dur + D7_PAD_D for c in tc])
    return {"d7_near": int(near.sum()), "d7_transits": int(len(tc)),
            "d7_share": float(near.mean())}


# ------------------------------------------------------------------- rules

def detection_fails(r, thr):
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
    if r["d7_transits"] and r["d7_share"] >= 0.5:
        fails.append("D7 half or more of the transits sit at a momentum dump or a segment edge")
    return fails


def detection_stat(r):
    """Threshold step 2: the smallest of D2, D3 and D3b SNRs, or None when a rule that does not
    depend on the threshold fails (D1, D4, D7, the depth part of D3)."""
    if (r["n_transits"] < 3 or r["max_share"] > 0.5 or r["depth"] <= r["null_max"]
            or (r["d7_transits"] and r["d7_share"] >= 0.5)):
        return None
    v = [r["snr_red"], r["snr_null"]] + ([r["snr_same"]] if r.get("snr_same") is not None else [])
    return min(v)


# ------------------------------------------------------------------- one star

STOP_TOO_FEW = "stopped: too few points after masks"  # the stop reason in the star's L3 record


def points_left(star, mask_fn):
    """Search points with a finite flux that `mask_fn` leaves."""
    return sum(int((~mask_fn(np.asarray(x.time.value, float)) & np.isfinite(v1.vals(x.flux))).sum())
               for x in star["search"])


def prepare_masked(star, mask_fn, pmax):
    """L.prepare, after a check that the masks leave a point (else TooFewPoints)."""
    if points_left(star, mask_fn) == 0:
        raise L.TooFewPoints("no points left after the masks")
    return L.prepare(star, mask_fn=mask_fn, pmax=pmax)


def fit_and_measure(star, P, t0, dur, found_fn, pmax):
    """Prepare with the transit (and earlier signals) masked, fit the ephemeris, prepare again
    with the fitted transit masked, and measure with v1 `measure_signal`."""
    def mask_with(P_, t0_, dur_):
        return lambda t: v1.in_transit(t, P_, t0_, dur_, scale=v1.mask_scale(P_, dur_)) | found_fn(t)
    raw, flat = prepare_masked(star, mask_with(P, t0, dur), pmax)
    t = np.asarray(flat.time.value, float)
    fit = refine(t, v1.vals(flat.flux), P, t0, dur, found_fn(t), star)
    if fit is not None:
        P, t0, dur = fit["P"], fit["t0"], fit["t14"]
        raw, flat = prepare_masked(star, mask_with(P, t0, dur), pmax)
        t = np.asarray(flat.time.value, float)
    star["search_stitched"] = raw  # v1 measure_signal reads centroid and background here
    res = v1.measure_signal(star, flat, P, t0, dur, found_fn(t))
    res["ephemeris_fit"] = fit
    res["P_err"] = fit["P_err"] if fit else None
    res["t0_err"] = fit["t0_err"] if fit else None
    res["duration_err"] = fit["t14_err"] if fit else None
    eps = res["_per_transit"][0]
    res.update(d7(star, np.asarray(raw.time.value, float), P, t0, dur, eps))
    return res, raw, flat


def analyse(star, thr, flux_transform=None, inject=None, threads=1):
    """Up to 3 signals. `flux_transform` (inversion) and `inject` (a model, multiplied in) act on
    the L1 light curves before L2. Returns the signals with their detection results."""
    L.rotation(star)  # on the light curves as loaded, so every run of the star uses one window
    if inject is not None or flux_transform is not None:
        new = []
        for lc in star["search"]:
            lc = lc.copy()
            if inject is not None:
                lc.flux = lc.flux * inject(lc.time.value)
            if flux_transform is not None:
                lc.flux = flux_transform(lc.flux)
            new.append(lc)
        star = dict(star, search=new)
    t_all = np.concatenate([np.asarray(lc.time.value, float) for lc in star["search"]])
    pmax = L.p_max(t_all)
    found = []  # (P, t0, dur) of earlier signals

    def found_fn(t):
        m = np.zeros(len(t), bool)
        for P_, t0_, d_ in found:
            m |= v1.in_transit(t, P_, t0_, d_, scale=v1.mask_scale(P_, d_))
        return m
    signals, repeats, stopped = [], [], None
    cap = L.duration_cap(star)
    for _ in range(MAX_SEARCHES):
        if len(signals) >= N_SIGNALS:
            break
        try:  # masks that leave too few points stop the search, with the signals before kept
            raw, flat = prepare_masked(star, found_fn, pmax) if found else L.prepare(star, mask_fn=None, pmax=pmax)
            t = np.asarray(flat.time.value, float)
            keep = ~found_fn(t)
            if keep.sum() < 1000:
                break
            tb, fb, eb = L.binned(flat, keep)
            pk = tls(tb, fb, eb, pmax, star, threads)
            if not np.isfinite(pk["period"]) or pk["period"] <= 0:
                break
            # TLS searches its full duration grid; a fast rotator's cap is applied after it, to the
            # peak's duration before the ephemeris fit and in the fit (RULES_V2.md change 3)
            dur0 = pk["duration"] if cap is None else min(pk["duration"], cap)
            res, raw, flat = fit_and_measure(star, pk["period"], pk["T0"], dur0, found_fn, pmax)
            # v1 change 2, period doubling: odd-even fails and one parity shows no transit. Only when
            # 2P is within the longest period searched (RULES_V2.md line 15, change 9), else P stays
            # with its odd-even fail
            if res.get("oddeven_sigma") is not None and res["oddeven_sigma"] >= 3:
                so = res["depth_odd"] / res["depth_odd_err"]
                se = res["depth_even"] / res["depth_even_err"]
                if min(so, se) < 3 <= max(so, se) and 2 * res["period"] <= pmax:
                    t0d = res["t0"] + (res["period"] if so > se else 0.0)
                    res2, raw2, flat2 = fit_and_measure(star, 2 * res["period"], t0d,
                                                        res["duration"], found_fn, pmax)
                    res2["period_doubled_from"] = res["period"]
                    res, raw, flat = res2, raw2, flat2
        except L.TooFewPoints:
            if not found:
                raise
            stopped = STOP_TOO_FEW
            break
        res["tls"] = pk
        res["tls_duration_cut_to_cap"] = bool(dur0 < pk["duration"])
        rot = same_source(res["period"], [star["_prot"]]) if star.get("_prot") else None
        if rot is not None:  # change 13: the mask holds only if P_rot survives the signal's own masking
            survives, prot_after = L.rotation_survives(star, res["period"], res["t0"], res["duration"])
            if not survives:
                res["rotation_recheck"] = {"prot_d": rot[0], "n": rot[1], "prot_after_mask_d": prot_after,
                                           "survives": False}
                rot = None
        if rot is not None:  # the star's rotation: masked like a repeat, not counted (change 8)
            repeats.append({"period": res["period"], "t0": res["t0"], "duration": res["duration"],
                            "snr_red": res.get("snr_red"), "rotation": True, "prot_d": rot[0], "n": rot[1],
                            "prot_after_mask_d": prot_after})
            found.append((res["period"], res["t0"], res["duration"]))
            continue
        same = same_source(res["period"], [f[0] for f in found])
        if same is not None:  # masked, and not counted toward N_SIGNALS (RULES_V2.md change 3)
            repeats.append({"period": res["period"], "t0": res["t0"], "duration": res["duration"],
                            "snr_red": res.get("snr_red"), "same_as_period": same[0], "n": same[1],
                            **({"rotation_recheck": res["rotation_recheck"]} if "rotation_recheck" in res else {})})
            found.append((res["period"], res["t0"], res["duration"]))
            continue
        res["detection_fails"] = detection_fails(res, thr)
        res["detection_stat"] = detection_stat(res)
        res["_flat"], res["_raw"] = flat, raw
        signals.append(res)
        found.append((res["period"], res["t0"], res["duration"]))
    star["l3"] = {"prot_d": star.get("_prot"), "prot_fap": star.get("_prot_fap"),
                  "prot_peak_d": star.get("_prot_peak_d"), "prot_edge": star.get("_prot_edge"),
                  "prot_box": star.get("_prot_box"),
                  "window_d": L.window(star, pmax), "duration_cap_d": cap,
                  "tls_grid": "full" + ("; the duration cap applied after TLS" if cap is not None else ""),
                  "repeats": repeats, **({"search_stopped": stopped} if stopped else {})}
    return signals, star


def same_source(P, earlier):
    """(earlier period, ratio) when P is within 1% of an earlier signal's period, or of n or 1/n
    times it for n = 2 to 3. None otherwise."""
    for Pe in earlier:
        for n in SAME_SOURCE_N:
            for r in ((n,) if n == 1 else (n, 1 / n)):
                if abs(P - r * Pe) < 0.01 * r * Pe:
                    return Pe, r
    return None
