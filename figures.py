"""One review sheet a signal: the guide's figure set, plus correlated-noise panels."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import lib  # noqa: E402

TLAB = "Time (BTJD = BJD - 2457000)"


def binned(x, y, width):
    edges = np.arange(x.min(), x.max() + width, width)
    idx = np.digitize(x, edges)
    cnt = np.bincount(idx)
    s = np.bincount(idx, weights=y)
    s2 = np.bincount(idx, weights=y * y)
    ok = cnt >= 3
    xc = np.bincount(idx, weights=x)[ok] / cnt[ok]
    m = s[ok] / cnt[ok]
    e = np.sqrt(np.maximum(s2[ok] / cnt[ok] - m ** 2, 0) / cnt[ok])
    return xc, m, e


def sheet(star, r, title, path, catalogue=None):
    P, t0, dur = r["period"], r["t0"], r["duration"]
    flat = r["_flat"]
    t, f = flat.time.value, lib.vals(flat.flux)
    ppt = 1e3
    fig, ax = plt.subplots(4, 3, figsize=(16, 17))
    ax = ax.ravel()

    # 1 light curve, transits marked
    a = ax[0]
    a.plot(t, (f - 1) * ppt, ".", ms=1, color="0.6")
    xb, yb, _ = binned(t, f, 30 / 1440)
    a.plot(xb, (yb - 1) * ppt, ".", ms=2, color="k")
    tc = t0 + P * np.arange(np.floor((t.min() - t0) / P), np.ceil((t.max() - t0) / P) + 1)
    tc = tc[(tc >= t.min()) & (tc <= t.max())]
    lo = np.nanpercentile((f - 1) * ppt, 0.2)
    a.plot(tc, np.full(len(tc), lo * 1.15), "^", color="C3", ms=6, label="predicted transit")
    a.set(xlabel=TLAB, ylabel="Flux - 1 (ppt)", title=f"Detrended light curve, sectors {star['search_sectors']}")
    a.legend(loc="lower right", fontsize=8)

    # 2 periodogram
    a = ax[1]
    pp, pw = r["_pg"]
    a.plot(pp, pw, "k-", lw=0.5)
    for k, ls in ((1, "-"), (0.5, "--"), (2, ":"), (1 / 3, "-."), (3, "-.")):
        if pp.min() <= P * k <= pp.max():
            a.axvline(P * k, color="C3", ls=ls, lw=0.8, alpha=0.7)
    a.set(xscale="log", xlabel="Period (days)", ylabel="BLS power",
          title=f"BLS: P = {P:.5f} d, SDE {r['bls_sde']:.1f}; lines at P, P/2, 2P, P/3, 3P")

    # 3 folded transit with model
    a = ax[2]
    x = lib.phase_time(t, P, t0) * 24
    w = np.abs(x) < 3 * dur * 24
    a.plot(x[w], (f[w] - 1) * ppt, ".", ms=1.5, color="0.65")
    xb, yb, eb = binned(x[w], f[w], 10 / 60)
    a.errorbar(xb, (yb - 1) * ppt, eb * ppt, fmt="o", ms=3, color="k", label="10-min bins")
    if r.get("fit"):
        fx = np.linspace(x[w].min(), x[w].max(), 800)
        fp = r["fit"]
        a.plot(fx, (lib.trapezoid(fx / 24, fp["tc"], fp["depth"], fp["t14"], fp["frac"]) - 1) * ppt,
               "C3-", lw=1.5, label=f"trapezoid, ingress {fp['frac']:.2f} of T14")
    a.set(xlabel="Hours from mid-transit", ylabel="Flux - 1 (ppt)",
          title=f"Folded: depth {r['depth']*1e6:.0f} ± {r['depth_err']*1e6:.0f} ppm, {r['n_transits']} transits")
    a.legend(fontsize=8)

    # 4 odd-even
    a = ax[3]
    ep = lib.epoch_index(t, P, t0)
    for par, name, mk, off in ((1, "odd", "o", -1), (0, "even", "s", 1)):
        m = w & (ep % 2 == par)
        if m.sum() < 5:
            continue
        xb, yb, eb = binned(x[m], f[m], 15 / 60)
        shift = off * 3 * dur * 24
        a.errorbar(xb + shift, (yb - 1) * ppt, eb * ppt, fmt=mk, ms=3, mfc="none" if par else "k",
                   color="k", label=f"{name}: {r['depth_' + name]*1e6:.0f} ± {r['depth_' + name + '_err']*1e6:.0f} ppm")
        a.hlines(-r["depth_" + name] * ppt, shift - dur * 12, shift + dur * 12, color="C3")
    a.set(xlabel="Hours (odd shifted left, even shifted right)", ylabel="Flux - 1 (ppt)",
          title=f"Odd-even: differ by {r['oddeven_sigma'] or 0:.1f} sigma")
    a.legend(fontsize=8)

    # 5 secondary at phase 0.5
    a = ax[4]
    ph = ((t - t0) / P) % 1
    xb, yb, eb = binned(ph, f, max(dur / P / 2, 0.002))
    a.errorbar(xb, (yb - 1) * ppt, eb * ppt, fmt=".", ms=2, color="k", elinewidth=0.5)
    a.axvspan(0.5 - 0.5 * dur / P, 0.5 + 0.5 * dur / P, color="C0", alpha=0.2, label="phase 0.5 window")
    sec = r.get("sec_depth")
    sec = 0.0 if sec is None or not np.isfinite(sec) else sec  # no data at phase 0.5
    err = r["depth_err"] if np.isfinite(r["depth_err"]) else 1e-5
    a.set(xlabel="Orbital phase", ylabel="Flux - 1 (ppt)",
          ylim=(-4 * max(err, 1e-5) * ppt - abs(sec) * ppt, 4 * max(err, 1e-5) * ppt),
          title=f"Secondary: {sec*1e6:.0f} ppm ({r.get('sec_sigma') or 0:.1f} sigma); "
                f"deepest other dip {r['anyphase_sigma']:.1f} sigma")
    a.legend(fontsize=8)

    # 6 noise at other times
    a = ax[5]
    nd = r["_null_depths"] * 1e6
    a.hist(nd, bins=60, color="0.6", label=f"{len(nd)} boxes at other periods and phases")
    a.axvline(r["depth"] * 1e6, color="C3", lw=2, label="signal")
    a.set(xlabel="Box depth (ppm)", ylabel="Count", yscale="log",
          title=f"Noise at other times: signal {r['snr_null']:.1f} robust sigma")
    a.legend(fontsize=8)

    # 7 binned rms against bin size (correlated noise)
    a = ax[6]
    oot = ~lib.in_transit(t, P, t0, dur, scale=lib.mask_scale(P, dur, 3.0))
    tt, rr = t[oot], f[oot] - np.median(f[oot])
    cad = np.median(np.diff(tt))
    sizes = np.unique(np.round(np.logspace(0, np.log10(max(4 * dur / cad, 10)), 20)).astype(int))
    rms = []
    for n in sizes:
        edges = np.arange(tt.min(), tt.max() + n * cad, n * cad)
        idx = np.digitize(tt, edges)
        cnt = np.bincount(idx)
        s = np.bincount(idx, weights=rr)
        ok = cnt >= 0.8 * n
        rms.append(np.std(s[ok] / cnt[ok]) if ok.sum() > 5 else np.nan)
    rms = np.array(rms)
    a.loglog(sizes * cad * 24, rms * 1e6, "ko-", ms=3, label="measured")
    a.loglog(sizes * cad * 24, rms[0] / np.sqrt(sizes) * 1e6, "C3--", label="white noise")
    a.axvline(dur * 24, color="C0", ls=":", label="transit duration")
    a.set(xlabel="Bin size (hours)", ylabel="RMS (ppm)",
          title=f"Correlated noise: beta {r['beta']:.2f}, red noise {r['sigma_r']*1e6:.0f} ppm")
    a.legend(fontsize=8)

    # 8 per-transit depths
    a = ax[7]
    e, d, s = r["_per_transit"]
    a.errorbar(e, d * 1e6, s * 1e6, fmt="o", color="k", ms=4)
    a.axhline(r["depth"] * 1e6, color="C3", label="mean depth")
    a.axhline(0, color="0.5", lw=0.5)
    p = r.get("depth_chi2_p")
    a.set(xlabel="Transit number", ylabel="Depth (ppm)",
          title=f"Per-transit depths: largest share {r['max_share']:.0%}"
                + (f", chi-square p {p:.3g}" if p is not None else ""))
    a.legend(fontsize=8)

    # 9 hold-out prediction
    a = ax[8]
    if "_holdout" in r:
        hf, hP, ht0, hdur = r["_holdout"]
        hx = lib.phase_time(hf.time.value, hP, ht0) * 24
        hw = np.abs(hx) < 3 * hdur * 24
        a.plot(hx[hw], (lib.vals(hf.flux)[hw] - 1) * ppt, ".", ms=1.5, color="0.65")
        if hw.sum() > 10:
            xb, yb, eb = binned(hx[hw], lib.vals(hf.flux)[hw], 15 / 60)
            a.errorbar(xb, (yb - 1) * ppt, eb * ppt, fmt="o", ms=3, color="k")
        a.hlines(-r["depth"] * ppt, -hdur * 12, hdur * 12, color="C3", label="predicted depth")
        a.axvspan(-r.get("timing_err_d", 0) * 24, r.get("timing_err_d", 0) * 24, color="C0", alpha=0.15,
                  label="timing error")
        a.legend(fontsize=8)
    a.set(xlabel="Hours from predicted mid-transit", ylabel="Flux - 1 (ppt)",
          title=f"Hold-out sector {star['holdout_sector']}: {r.get('prediction', 'n/a')[:40]}")

    # 10, 11 centroid and background per transit
    raw = star["search_stitched"]
    rt = raw.time.value
    for a, cols, lab in ((ax[9], ("centroid_col", "centroid_row"), "Centroid shift (milli-pixel)"),
                         (ax[10], ("sap_bkg",), "Background change (e/s)")):
        for col, mk in zip(cols, ("o", "s")):
            sh = lib.local_shift(rt, lib.vals(raw[col]), P, t0, dur, np.unique(e))
            if sh:
                v = np.array([q[0] for q in sh])
                er = np.array([q[1] for q in sh])
                ee = np.array([q[2] for q in sh])
                scale = 1e3 if "centroid" in col else 1
                a.errorbar(ee, v * scale, er * scale, fmt=mk, ms=4, color="k",
                           mfc="none" if mk == "s" else "k", label=col)
        a.axhline(0, color="0.5", lw=0.5)
        a.set(xlabel="Transit number", ylabel=lab)
        a.legend(fontsize=8)
    ax[9].set_title(f"Centroid in transit: {r.get('centroid_sigma') or 0:.1f} sigma, "
                    f"{r.get('centroid_shift_arcsec') or 0:.2f} arcsec")
    ax[10].set_title(f"Background (SAP_BKG): largest rise {r.get('bkg_max_sigma') or 0:.1f} sigma")

    # 12 verdicts
    a = ax[11]
    a.axis("off")
    fails, flags = lib.vetting_verdict(r)
    lines = [f"Red-noise SNR {r['snr_red']:.1f}   noise-at-other-times {r['snr_null']:.1f} sigma",
             f"Rp {r['rp_rjup'] or 0:.2f} RJup   density ratio {r['rho_ratio'] or 0:.2f}",
             f"TLS: " + (f"P {r['tls']['period']:.5f} d, SDE {r['tls']['SDE']:.1f}" if r.get("tls") else "not run"),
             f"Pipeline: {r.get('pipeline', 'n/a')}", ""]
    if catalogue:
        lines.insert(0, catalogue)
    lines += ["Detection fails:"] + ["  " + x for x in r["detection_fails"] or ["none"]]
    lines += ["Vetting fails:"] + ["  " + x for x in fails or ["none"]]
    lines += ["Flags:"] + ["  " + x for x in flags or ["none"]]
    a.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=8.5, wrap=True)

    fig.suptitle(title, fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(path, dpi=110)
    plt.close(fig)
