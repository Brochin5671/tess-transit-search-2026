"""Review of TIC 230133616 (SEARCH-B), points 2 and 3 of the review request of 2026-12-17.

Uses the frozen code (lib, ffi, vet) only to read and detrend light curves. Changes no rule,
threshold or code of the method. Writes into the review folder only.

Stages:
  1. light curves of every TESS-SPOC sector of the star, with CROWDSAP and FLFRCSAP
  2. depth of each transit and of each sector, in PDCSAP and in SAP flux
  3. a limb-darkened transit fit (no dilution, then with dilution free), by MCMC
  4. a search for a secondary eclipse at every phase, and odd-even on all sectors
  5. figures
"""
import json
import os
import sys

import numpy as np

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(R)))
sys.path.insert(0, ROOT)
import lib  # noqa: E402
import ffi  # noqa: E402
import vet  # noqa: E402
import lightkurve as lk  # noqa: E402
from astropy.io import fits  # noqa: E402
from scipy import optimize, stats  # noqa: E402
from transitleastsquares import transit_model as tmod  # noqa: E402

TIC = 230133616
SEARCH = list(range(73, 85))
HOLD = 86
EXTRA = [40, 47, 48, 49, 50, 51, 52, 53, 54, 56, 57, 59, 60]  # TESS-SPOC sectors the method did not use
ALL = sorted(EXTRA + SEARCH + [HOLD])
rec = None
for line in open(os.path.join(ROOT, "results", "discovery", "SEARCH-B.jsonl")):
    x = json.loads(line)
    if x["tic"] == TIC:
        rec = x["signals"][0]["signal"]
P, T0, DUR = rec["period"], rec["t0"], rec["duration"]  # the method's ephemeris and 8-hour box
TIC_R, TIC_R_E, TIC_RHO, TIC_RHO_E = 2.52696, 0.151721, 0.102237, 0.025275  # ExoFOP, TIC v8.2
TEFF, LOGG = 6162.0, 3.70106
OUT = R
G = 6.674e-8
RSUN_RJUP = 9.731
rng = np.random.default_rng(20261217)


def role(s):
    return "search" if s in SEARCH else ("hold-out" if s == HOLD else "outside the method")


# ------------------------------------------------------------------- 1. light curves

def read_flux(path, col):
    lc = lk.read(path, quality_bitmask="default", flux_column=col)
    return lib.mask_orbit_edges(lib.clean(lc))


def load():
    secs = {}
    for s in ALL:
        path = ffi.download(TIC, s)
        h0, h1 = fits.getheader(path, 0), fits.getheader(path, 1)
        out = {"sector": s, "role": role(s), "camera": h0.get("CAMERA"), "ccd": h0.get("CCD"),
               "crowdsap": h1.get("CROWDSAP"), "flfrcsap": h1.get("FLFRCSAP"),
               "npix_sap": h1.get("NPIXSAP"), "cadence_s": None}
        for col, key in (("pdcsap_flux", "pdc"), ("sap_flux", "sap")):
            lc = read_flux(path, col)
            t, f = vet.masked_flat(lc, P, T0, DUR)
            ok = np.isfinite(f)
            out[key] = (t[ok], f[ok])
        t = out["pdc"][0]
        out["cadence_s"] = float(np.round(np.median(np.diff(t)) * 86400))
        secs[s] = out
    return secs


def sector_noise(t, f, dur):
    oot = ~lib.in_transit(t, P, T0, DUR, scale=lib.mask_scale(P, DUR, 3.0))
    sw, sr, beta = lib.noise_model(t, f, oot, dur)
    return sw, sr, beta


# ------------------------------------------------------------------- 2. depths

def transit_depths(secs, key):
    """Box depth of each transit at the method's ephemeris and 8-hour box, its error as in
    lib.measure_signal (white noise per point and red noise per transit), and whether it is full
    (at least half the expected in-box points, as D1 counts)."""
    rows = []
    for s, d in secs.items():
        t, f = d[key]
        sw, sr, _ = sector_noise(t, f, DUR)
        cad = np.median(np.diff(t))
        eps, dep, n = lib.box_depths(t, f, P, T0, DUR)
        for e, x, k in zip(eps, dep, n):
            rows.append({"sector": s, "role": d["role"], "epoch": int(e), "tc": T0 + e * P,
                         "depth": float(x), "err": float(np.sqrt(sw ** 2 / k + sr ** 2)),
                         "n": int(k), "full": bool(k >= 0.5 * DUR / cad)})
    return rows


def sector_depths(secs, key):
    rows = []
    for s, d in secs.items():
        t, f = d[key]
        n_tr, dep, err = vet.snr_at(t, f, P, T0, DUR)
        rows.append({"sector": s, "role": d["role"], "n_tr": n_tr,
                     "depth": dep if n_tr else None, "err": err if n_tr else None,
                     "crowdsap": d["crowdsap"], "flfrcsap": d["flfrcsap"],
                     "camera": d["camera"], "ccd": d["ccd"], "npix_sap": d["npix_sap"],
                     "cadence_s": d["cadence_s"]})
    return rows


def const_chi2(x, e):
    x, e = np.asarray(x, float), np.asarray(e, float)
    w = 1 / e ** 2
    mu = np.sum(w * x) / w.sum()
    chi2 = float(np.sum(((x - mu) / e) ** 2))
    return float(mu), float(np.sqrt(1 / w.sum())), chi2, len(x) - 1, float(stats.chi2.sf(chi2, len(x) - 1))


# ------------------------------------------------------------------- 3. transit fit

def claret_u():
    tab = np.genfromtxt(os.path.join(os.path.dirname(tmod.__file__), "ld_claret_tess.csv"),
                        delimiter=",", names=True)
    pts = np.c_[tab["logg"], tab["Teff"]]
    from scipy.interpolate import griddata
    sel = (np.abs(tab["logg"] - LOGG) <= 0.5) & (np.abs(tab["Teff"] - TEFF) <= 200)
    u1 = float(griddata(pts[sel], tab["a"][sel], (LOGG, TEFF)))
    u2 = float(griddata(pts[sel], tab["b"][sel], (LOGG, TEFF)))
    return [u1, u2]


U = claret_u()


def fit_data(secs, sectors, half=0.6, bin_min=10.0):
    """PDCSAP points within `half` days of each full transit, in 10-minute bins (per transit),
    with the bin's white-noise error. Returns times, flux, errors and the exposure of each bin."""
    T, F, E, X = [], [], [], []
    for s in sectors:
        t, f = secs[s]["pdc"]
        sw, sr, beta = sector_noise(t, f, DUR)
        k = max(beta, 1.0) if np.isfinite(beta) else 1.0
        x = lib.phase_time(t, P, T0)
        w = np.abs(x) < half
        ep = lib.epoch_index(t[w], P, T0)
        for e in np.unique(ep):
            m = ep == e
            tt, ff = t[w][m], f[w][m]
            # keep transits with points across the whole transit
            if (np.abs(lib.phase_time(tt, P, T0)) < 0.5 * DUR).sum() < 0.5 * DUR / np.median(np.diff(tt)):
                continue
            idx = np.floor((tt - tt[0]) / (bin_min / 1440)).astype(int)
            cnt = np.bincount(idx)
            ok = cnt > 0
            tb = np.bincount(idx, tt)[ok] / cnt[ok]
            fb = np.bincount(idx, ff)[ok] / cnt[ok]
            T.append(tb)
            F.append(fb)
            E.append(k * sw / np.sqrt(cnt[ok]))
            X.append(np.full(ok.sum(), bin_min / 1440))
    return np.concatenate(T), np.concatenate(F), np.concatenate(E), np.concatenate(X)


SUB = np.linspace(-0.4, 0.4, 5)  # sub-samples across each 10-minute bin


def model(theta, t, expo, dil=False):
    t0, per, k, la, b = theta[:5]
    D = theta[5] if dil else 1.0
    a = 10 ** la
    inc = np.degrees(np.arccos(np.clip(b / a, 0, 1)))
    tt = (t[:, None] + SUB[None, :] * expo[:, None]).ravel()
    z = tmod.sky_separation(tt, t0, per, a, inc)  # as tmod.light_curve, circular orbit
    m = np.ones(len(tt))
    w = z < 1 + k  # the model is evaluated only where the disks overlap
    if w.any():
        m[w] = 1 - tmod.occulted_fraction(z[w], k, U, "quadratic", nodes=24)  # 24 nodes: see check below
    m = m.reshape(len(t), -1).mean(1)
    return 1 - D * (1 - m)


def logp(theta, t, f, e, expo, dil=False):
    t0, per, k, la, b = theta[:5]
    if not (0.005 < k < 0.5 and 0.3 < la < 2.5 and 0 <= b < 1 + k and abs(per - P) < 0.01
            and abs(t0 - T0) < 0.1):
        return -np.inf
    if dil and not (0.02 <= theta[5] <= 1.0):
        return -np.inf
    r = (f - model(theta, t, expo, dil)) / e
    return -0.5 * np.sum(r * r)


def stretch(lp, p0, nsteps, a=2.0):
    """Affine-invariant ensemble sampler (Goodman and Weare 2010), stretch move."""
    nw, nd = p0.shape
    x = p0.copy()
    lx = np.array([lp(v) for v in x])
    chain = np.empty((nsteps, nw, nd))
    acc = 0
    for i in range(nsteps):
        for half in (0, 1):
            s = np.arange(half, nw, 2)
            o = np.arange(1 - half, nw, 2)
            z = ((a - 1) * rng.random(len(s)) + 1) ** 2 / a
            y = x[o][rng.integers(len(o), size=len(s))]
            prop = y + z[:, None] * (x[s] - y)
            lpp = np.array([lp(v) for v in prop])
            q = (nd - 1) * np.log(z) + lpp - lx[s]
            ok = np.log(rng.random(len(s))) < q
            x[s[ok]], lx[s[ok]] = prop[ok], lpp[ok]
            acc += ok.sum()
        chain[i] = x
    return chain, acc / (nsteps * nw)


def run_fit(t, f, e, expo, dil, nsteps=2500, burn=800):
    k0 = np.sqrt(rec["depth"])
    p0 = [T0, P, k0, np.log10(20.0), 0.3] + ([0.9] if dil else [])
    lo = [T0 - 0.05, P - 0.005, 0.01, 0.5, 0.0] + ([0.05] if dil else [])
    hi = [T0 + 0.05, P + 0.005, 0.4, 2.0, 1.0] + ([1.0] if dil else [])
    r = optimize.least_squares(lambda th: (f - model(th, t, expo, dil)) / e, p0, bounds=(lo, hi),
                               x_scale=[1e-3, 1e-4, 1e-3, 1e-2, 0.05] + ([0.05] if dil else []))
    best = r.x
    nd = len(best)
    scale = np.array([3e-4, 2e-5, 1e-3, 1e-2, 0.05] + ([0.03] if dil else []))
    walkers = []
    while len(walkers) < 4 * nd:
        v = best + scale * rng.standard_normal(nd)
        if dil:
            v[5] = min(v[5], 1.0)
        v[4] = abs(v[4])
        if np.isfinite(logp(v, t, f, e, expo, dil)):
            walkers.append(v)
    chain, acc = stretch(lambda th: logp(th, t, f, e, expo, dil), np.array(walkers), nsteps)
    flat = chain[burn:].reshape(-1, nd)
    chi2 = float(-2 * logp(np.median(flat, 0), t, f, e, expo, dil))
    return {"best_ls": best.tolist(), "acceptance": float(acc), "chi2": chi2, "n": len(t)}, flat


def derived(flat, dil):
    t0, per, k, la, b = flat[:, :5].T
    a = 10 ** la
    D = flat[:, 5] if dil else np.ones(len(flat))
    inc = np.arccos(b / a)
    sq = lambda x: np.sqrt(np.clip(x, 0, None))  # noqa: E731
    t14 = per / np.pi * np.arcsin(sq((1 + k) ** 2 - b ** 2) / (a * np.sin(inc)))
    t23 = per / np.pi * np.arcsin(sq((1 - k) ** 2 - b ** 2) / (a * np.sin(inc)))
    rho = 3 * np.pi * a ** 3 / (G * (per * 86400) ** 2)
    return {"t0": t0, "P": per, "k": k, "a_R": a, "b": b, "D": D, "inc_deg": np.degrees(inc),
            "T14_h": t14 * 24, "T23_h": t23 * 24, "ingress_frac": (t14 - t23) / 2 / t14,
            "rho_circ_gcc": rho, "depth_true_ppm": k ** 2 * 1e6,
            "grazing": (b > 1 - k).astype(float),
            "rp_rjup_TICradius": k * TIC_R * RSUN_RJUP}


def summ(x):
    q = np.percentile(x, [0.15, 2.5, 16, 50, 84, 97.5, 99.85])
    return {"median": float(q[3]), "minus": float(q[3] - q[2]), "plus": float(q[4] - q[3]),
            "lo95": float(q[1]), "hi95": float(q[5]), "lo99.7": float(q[0]), "hi99.7": float(q[6])}


# ------------------------------------------------------------------- 4. secondary and odd-even

def secondary_search(secs, durations_h=(2, 4, 6, 8, 10, 12, 16), step=0.002):
    """Box depth at every phase (primary excluded), for each trial duration, from all sectors.
    Weighted by each sector's white noise; red noise per event from that sector at that duration."""
    t_all, f_all, w_all, sec_all = [], [], [], []
    for s, d in secs.items():
        t, f = d["pdc"]
        sw, _, _ = sector_noise(t, f, DUR)
        t_all.append(t)
        f_all.append(f)
        w_all.append(np.full(len(t), 1 / sw ** 2))
        sec_all.append(np.full(len(t), s))
    t, f, w, sc = map(np.concatenate, (t_all, f_all, w_all, sec_all))
    sc = sc.astype(int)
    cads = {s: d["cadence_s"] for s, d in secs.items()}
    ph = ((t - T0) / P) % 1.0
    out = {}
    for dh in durations_h:
        dur = dh / 24
        sr_s = {}
        for s, d in secs.items():
            tt, ff = d["pdc"]
            sr_s[s] = sector_noise(tt, ff, dur)[1]
        half = 0.5 * dur / P
        grid = np.arange(0.0, 1.0, step)
        dep, err, ntr = np.full(len(grid), np.nan), np.full(len(grid), np.nan), np.zeros(len(grid), int)
        order = np.argsort(ph)
        phs = ph[order]
        for i, c in enumerate(grid):
            # exclude boxes that overlap the primary (with one primary duration of margin)
            if min(c, 1 - c) < half + 1.5 * DUR / P:
                continue
            lo, hi = c - half, c + half
            idx = order[np.searchsorted(phs, lo):np.searchsorted(phs, hi)]
            if len(idx) < 10:
                continue
            ev = np.floor((t[idx] - T0) / P - c + 0.5).astype(int)
            evs, inv = np.unique(ev, return_inverse=True)
            cnt = np.bincount(inv)
            # keep events with at least half the expected points (each sector's own cadence)
            ev_first = np.zeros(len(evs), int)
            ev_first[inv[::-1]] = idx[::-1]  # one point of each event
            ev_sec_all = sc[ev_first]
            exp_n = dur / (np.array([cads[s] for s in ev_sec_all]) / 86400)
            good = cnt >= 0.5 * exp_n
            keep = good[inv]
            idx = idx[keep]
            if len(idx) < 10:
                continue
            ww = w[idx]
            dep[i] = float(np.sum(ww * (1 - f[idx])) / ww.sum())
            ev_sec = [int(s) for s in ev_sec_all[good]]
            n_e = len(ev_sec)
            var_red = np.sum([sr_s[s] ** 2 for s in ev_sec]) / n_e ** 2
            err[i] = float(np.sqrt(1 / ww.sum() + var_red))
            ntr[i] = n_e
        out[dh] = {"phase": grid, "depth": dep, "err": err, "n_events": ntr}
    return out


def odd_even(rows):
    full = [r for r in rows if r["full"]]
    res = {}
    for name, par in (("odd", 1), ("even", 0)):
        x = [r for r in full if r["epoch"] % 2 == par]
        d = np.array([r["depth"] for r in x])
        e = np.array([r["err"] for r in x])
        w = 1 / e ** 2
        mu = np.sum(w * d) / w.sum()
        err = max(np.sqrt(1 / w.sum()), np.std(d, ddof=1) / np.sqrt(len(d)))
        res[name] = {"n": len(d), "depth": float(mu), "err": float(err)}
    res["sigma"] = abs(res["odd"]["depth"] - res["even"]["depth"]) / np.hypot(res["odd"]["err"], res["even"]["err"])
    return res


def planck_ratio(t1, t2, lo=600e-9, hi=1000e-9):
    """Ratio of Planck photon counts of t1 over t2, over a top-hat 600 to 1000 nm band."""
    lam = np.linspace(lo, hi, 400)
    h, c, kb = 6.626e-34, 2.998e8, 1.381e-23
    n = lambda T: np.trapezoid(lam ** -4 / np.expm1(h * c / (lam * kb * T)), lam)  # noqa: E731
    return float(n(t1) / n(t2))


# ------------------------------------------------------------------- main

def main():
    secs = load()
    res = {"ephemeris": {"P": P, "t0": T0, "box_h": DUR * 24}, "limb_darkening_quadratic": U}
    tr = transit_depths(secs, "pdc")
    tr_sap = transit_depths(secs, "sap")
    sd = sector_depths(secs, "pdc")
    sd_sap = {r["sector"]: r for r in sector_depths(secs, "sap")}
    for r in sd:
        q = sd_sap[r["sector"]]
        r["depth_sap"], r["err_sap"] = q["depth"], q["err"]
    res["transits"] = tr
    res["transits_sap"] = tr_sap
    res["sectors"] = sd

    # depth constancy and the dilution corrections
    def group(rows, roles):
        x = [r for r in rows if r["role"] in roles and r.get("full", True) and r["depth"] is not None
             and (r.get("n_tr", 1) > 0)]
        return x
    tests = {}
    for label, roles in (("search", ("search",)), ("search+hold-out", ("search", "hold-out")),
                         ("all sectors", ("search", "hold-out", "outside the method"))):
        g = group(tr, roles)
        tests[f"per-transit PDCSAP, {label}"] = const_chi2([r["depth"] for r in g], [r["err"] for r in g])
        s = group(sd, roles)
        tests[f"per-sector PDCSAP, {label}"] = const_chi2([r["depth"] for r in s], [r["err"] for r in s])
        tests[f"per-sector SAP, {label}"] = const_chi2([r["depth_sap"] for r in s], [r["err_sap"] for r in s])
        c = np.array([r["crowdsap"] for r in s], float)
        dp = np.array([r["depth"] for r in s], float)
        ds = np.array([r["depth_sap"] for r in s], float)
        tests[f"Spearman PDCSAP depth vs CROWDSAP, {label}"] = list(map(float, stats.spearmanr(dp, c)))
        tests[f"Spearman SAP depth vs CROWDSAP, {label}"] = list(map(float, stats.spearmanr(ds, c)))
        tests[f"Spearman PDCSAP depth vs FLFRCSAP, {label}"] = list(map(float, stats.spearmanr(
            dp, np.array([r["flfrcsap"] for r in s], float))))
        # the depth SAP would show if PDC's crowding correction were exactly right: depth_pdc * CROWDSAP
        tests[f"SAP depth over PDCSAP depth vs CROWDSAP, {label}"] = [
            [r["sector"], r["depth_sap"] / r["depth"], r["crowdsap"]] for r in s]
    res["depth_tests"] = tests

    # transit fit on all sectors
    t, f, e, expo = fit_data(secs, ALL)
    fits_ = {}
    for dil in (False, True):
        info, flat = run_fit(t, f, e, expo, dil)
        der = derived(flat, dil)
        info["params"] = {k: summ(v) for k, v in der.items() if k != "grazing"}
        info["p_grazing"] = float(der["grazing"].mean())
        fits_["dilution free" if dil else "no dilution"] = info
        np.save(os.path.join(OUT, "data", f"chain_{'dilution' if dil else 'nodilution'}.npy"), flat)
    res["fit"] = fits_
    res["fit"]["data"] = {"points": int(len(t)), "sectors": ALL, "bins_min": 10,
                          "window_d": 0.6, "limb_darkening": "quadratic, Claret (2017) TESS table "
                          "in transitleastsquares, at Teff 6162 K and logg 3.70, fixed"}

    # secondary search and odd-even
    sec = secondary_search(secs)
    sec_sum = {}
    for dh, x in sec.items():
        ok = np.isfinite(x["depth"]) & (x["err"] > 0)
        snr = np.where(ok, x["depth"] / np.where(ok, x["err"], 1), np.nan)
        i, j = np.nanargmax(snr), np.nanargmin(snr)
        h = np.argmin(np.abs(x["phase"] - 0.5))
        sec_sum[str(dh)] = {"max_snr": float(snr[i]), "max_phase": float(x["phase"][i]),
                            "max_depth_ppm": float(x["depth"][i] * 1e6),
                            "min_snr": float(snr[j]), "min_phase": float(x["phase"][j]),
                            "phase_0.5_depth_ppm": float(x["depth"][h] * 1e6),
                            "phase_0.5_err_ppm": float(x["err"][h] * 1e6),
                            "upper_3sigma_any_phase_ppm": float(np.nanmax(x["depth"] + 3 * x["err"]) * 1e6),
                            "median_err_ppm": float(np.nanmedian(x["err"]) * 1e6)}
    res["secondary"] = sec_sum
    np.savez(os.path.join(OUT, "data", "secondary_search.npz"),
             **{f"{k}_{dh}": v for dh, x in sec.items() for k, v in x.items()})
    res["odd_even"] = {"search+hold-out": odd_even([r for r in tr if r["role"] != "outside the method"]),
                       "all sectors": odd_even(tr)}
    # expected secondary of a companion star of the fitted radius
    k_nd = fits_["no dilution"]["params"]["k"]["median"]
    res["expected_secondary_ppm"] = {
        str(tc): k_nd ** 2 * planck_ratio(tc, TEFF) * 1e6 for tc in (2800, 3000, 3200, 3400, 3600)}
    # the sector 57 TCE's other event (BTJD 2856.28)
    t57, f57 = secs[57]["pdc"]
    m = np.abs(t57 - 2856.281) < 0.5 * 8.36 / 24
    sw57, sr57, _ = sector_noise(t57, f57, DUR)
    res["s57_event_2856.28"] = {"n": int(m.sum()), "depth_ppm": float((1 - f57[m].mean()) * 1e6) if m.any() else None,
                                "err_ppm": float(np.sqrt(sw57 ** 2 / max(m.sum(), 1) + sr57 ** 2) * 1e6),
                                "phase": float(((2856.281 - T0) / P) % 1)}
    json.dump(res, open(os.path.join(OUT, "data", "review_results.json"), "w"), indent=1, default=float)
    np.savez(os.path.join(OUT, "data", "lightcurves.npz"),
             **{f"{k}_{s}_{i}": secs[s][k][i] for s in ALL for k in ("pdc", "sap") for i in (0, 1)})
    print("done")


if __name__ == "__main__":
    os.makedirs(os.path.join(OUT, "data"), exist_ok=True)
    main()
