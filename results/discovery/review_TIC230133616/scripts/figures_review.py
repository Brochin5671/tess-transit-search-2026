"""Figures for the review of TIC 230133616, from the outputs of review.py."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import review as rv  # noqa: E402

R = rv.R
D = os.path.join(R, "data")
FIG = os.path.join(R, "figures")
BLUE, ORANGE, GREY, INK = "#257de0", "#f47230", "0.65", "#191919"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "0.4", "axes.linewidth": 0.6,
                     "xtick.color": "0.3", "ytick.color": "0.3", "axes.labelcolor": INK,
                     "axes.grid": True, "grid.color": "0.9", "grid.linewidth": 0.5})

res = json.load(open(os.path.join(D, "review_results.json")))
lc = np.load(os.path.join(D, "lightcurves.npz"))
SECS = rv.ALL
T = {s: (lc[f"pdc_{s}_0"], lc[f"pdc_{s}_1"]) for s in SECS}
TS = {s: (lc[f"sap_{s}_0"], lc[f"sap_{s}_1"]) for s in SECS}
chain = np.load(os.path.join(D, "chain_nodilution.npy"))
theta = np.median(chain, 0)
P, T0 = theta[1], theta[0]


def binned(x, y, width):
    edges = np.arange(x.min(), x.max() + width, width)
    i = np.digitize(x, edges)
    n = np.bincount(i)
    ok = n >= 3
    xb = np.bincount(i, x)[ok] / n[ok]
    yb = np.bincount(i, y)[ok] / n[ok]
    eb = np.sqrt(np.maximum(np.bincount(i, y * y)[ok] / n[ok] - yb ** 2, 0) / n[ok])
    return xb, yb, eb


def model_curve(x_days):
    return rv.model(theta, T0 + x_days, np.zeros(len(x_days)))


def fold_figure():
    t = np.concatenate([T[s][0] for s in SECS])
    f = np.concatenate([T[s][1] for s in SECS])
    x = rv.lib.phase_time(t, P, T0)
    fig, ax = plt.subplots(4, 1, figsize=(8, 11), gridspec_kw={"height_ratios": [3, 1, 2, 2]})
    w = np.abs(x) < 0.6
    a = ax[0]
    a.plot(x[w] * 24, (f[w] - 1) * 1e6, ".", ms=1, color=GREY, rasterized=True, label="PDCSAP points")
    xb, yb, eb = binned(x[w], f[w], 20 / 1440)
    a.errorbar(xb * 24, (yb - 1) * 1e6, eb * 1e6, fmt="o", ms=3, color=INK, elinewidth=0.6, label="20-minute bins")
    xm = np.linspace(-0.6, 0.6, 1500)
    a.plot(xm * 24, (model_curve(xm) - 1) * 1e6, color=BLUE, lw=2, label="limb-darkened fit, no dilution")
    a.set_ylim(-9000, 3000)
    a.set_ylabel("Relative flux (ppm)")
    a.set_title(f"TIC 230133616, all {len(SECS)} TESS-SPOC sectors, folded at P = {P:.5f} d")
    a.legend(loc="lower right", frameon=False)
    a = ax[1]
    a.errorbar(xb * 24, (yb - model_curve(xb)) * 1e6, eb * 1e6, fmt="o", ms=3, color=INK, elinewidth=0.6)
    a.axhline(0, color=BLUE, lw=1)
    a.set_ylabel("Residual (ppm)")
    a.set_xlabel("Hours from mid-transit")
    a = ax[2]
    ph = ((t - T0) / P + 0.25) % 1 - 0.25
    pb, fb, ebb = binned(ph, f, 1 / 24 / P)
    a.errorbar(pb, (fb - 1) * 1e6, ebb * 1e6, fmt=".", ms=3, color=INK, elinewidth=0.5)
    a.axvline(0.5, color=ORANGE, lw=1, ls="--", label="phase 0.5")
    a.set_ylim(-1500, 800)
    a.set_xlim(-0.25, 0.75)
    a.set_ylabel("Relative flux (ppm)")
    a.set_title("Whole orbit, 1-hour bins (the primary runs off the bottom)")
    a.legend(loc="lower right", frameon=False)
    a = ax[3]
    s = np.load(os.path.join(D, "secondary_search.npz"))
    for dh in (2, 4, 6, 10, 12, 16):
        p, d, e = s[f"phase_{dh}"], s[f"depth_{dh}"], s[f"err_{dh}"]
        p = (p + 0.25) % 1 - 0.25
        o = np.argsort(p)
        a.plot(p[o], (d / e)[o], color=GREY, lw=0.6)
    p, d, e = s["phase_8"], s["depth_8"], s["err_8"]
    p = (p + 0.25) % 1 - 0.25
    o = np.argsort(p)
    a.plot(p[o], (d / e)[o], color=INK, lw=1.2, label="8-hour box")
    a.plot([], [], color=GREY, lw=0.6, label="2, 4, 6, 10, 12, 16-hour boxes")
    a.axhline(3, color=ORANGE, lw=1, ls="--")
    a.axhline(-3, color=ORANGE, lw=1, ls="--")
    a.axvline(0.5, color=ORANGE, lw=1, ls="--")
    a.set_xlim(-0.25, 0.75)
    a.set_ylabel("Secondary depth / error")
    a.set_xlabel("Orbital phase")
    a.set_title("Search for a secondary eclipse at every phase (dashed: ±3 sigma)")
    a.legend(loc="upper right", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fold.png"), dpi=150)
    plt.close(fig)


def transits_figure():
    rows = res["transits"]
    n = len(rows)
    nc = 5
    nr = int(np.ceil(n / nc))
    fig, ax = plt.subplots(nr, nc, figsize=(15, 2.3 * nr), sharex=True, sharey=True)
    ax = ax.ravel()
    xm = np.linspace(-0.6, 0.6, 600)
    for a, r in zip(ax, rows):
        t, f = T[r["sector"]]
        x = t - (rv.T0 + r["epoch"] * rv.P)
        w = np.abs(x) < 0.6
        a.plot(x[w] * 24, (f[w] - 1) * 1e6, ".", ms=1, color=GREY, rasterized=True)
        bw = (40 if np.median(np.diff(t)) > 300 / 86400 else 20) / 1440  # 40-minute bins for 600-s data
        if w.sum() > 10:
            xb, yb, eb = binned(x[w], f[w], bw)
            a.errorbar(xb * 24, (yb - 1) * 1e6, eb * 1e6, fmt="o", ms=2, color=INK, elinewidth=0.5)
        ts, fs = TS[r["sector"]]
        xs = ts - (rv.T0 + r["epoch"] * rv.P)
        ws = np.abs(xs) < 0.6
        if ws.sum() > 10:
            xb, yb, eb = binned(xs[ws], fs[ws], bw)
            a.plot(xb * 24, (yb - 1) * 1e6, "-", lw=0.9, color=ORANGE)
        a.plot(xm * 24, (rv.model(theta, rv.T0 + xm, np.zeros(len(xm))) - 1) * 1e6, color=BLUE, lw=1.2)
        tag = {"search": "search", "hold-out": "HOLD-OUT", "outside the method": "not used by method"}[r["role"]]
        full = "" if r["full"] else ", partial"
        a.set_title(f"S{r['sector']} epoch {r['epoch']} ({tag}{full})\n"
                    f"box depth {r['depth']*1e6:.0f} ± {r['err']*1e6:.0f} ppm", fontsize=8)
    for a in ax[n:]:
        a.axis("off")
    ax[0].set_ylim(-10000, 4000)
    for a in ax[::nc]:
        a.set_ylabel("ppm")
    for a in ax[(nr - 1) * nc:]:
        a.set_xlabel("Hours from predicted mid-transit")
    fig.suptitle("TIC 230133616, each PDCSAP transit (grey: points; black: bins of 20 minutes, 40 for sectors 40 to 54; orange: SAP flux, same bins; blue: global fit)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "transits.png"), dpi=130)
    plt.close(fig)


def depth_figure():
    sec = [r for r in res["sectors"] if r["n_tr"]]
    fig, ax = plt.subplots(3, 1, figsize=(9, 9), sharex=True, gridspec_kw={"height_ratios": [3, 1.3, 1.3]})
    a = ax[0]
    tr = [r for r in res["transits"] if r["full"]]
    a.errorbar([r["sector"] + 0.15 for r in tr], [r["depth"] * 1e6 for r in tr],
               [r["err"] * 1e6 for r in tr], fmt="o", mfc="white", ms=4, color=GREY, elinewidth=0.6,
               label="each full transit")
    for roles, mk, col, lab in ((("search",), "o", INK, "sector, search"),
                                (("hold-out",), "s", ORANGE, "sector, hold-out"),
                                (("outside the method",), "D", BLUE, "sector, not used by the method")):
        g = [r for r in sec if r["role"] in roles]
        a.errorbar([r["sector"] for r in g], [r["depth"] * 1e6 for r in g], [r["err"] * 1e6 for r in g],
                   fmt=mk, ms=6, color=col, elinewidth=1, label=lab)
    mu = res["depth_tests"]["per-sector PDCSAP, all sectors"][0]
    a.axhline(mu * 1e6, color="0.4", lw=1, ls="--", label=f"weighted mean {mu*1e6:.0f} ppm")
    a.set_ylabel("Box depth, PDCSAP (ppm)")
    a.legend(frameon=False, fontsize=8, ncol=2, loc="lower left")
    a.set_title("TIC 230133616: depth per sector and per transit, with the SPOC dilution values")
    a = ax[1]
    a.plot([r["sector"] for r in res["sectors"]], [r["crowdsap"] for r in res["sectors"]], "o", color=INK, ms=4)
    a.set_ylabel("CROWDSAP")
    a = ax[2]
    a.plot([r["sector"] for r in res["sectors"]], [r["flfrcsap"] for r in res["sectors"]], "o", color=INK, ms=4)
    a.set_ylabel("FLFRCSAP")
    a.set_xlabel("TESS sector")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "depth_per_sector.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    fold_figure()
    transits_figure()
    depth_figure()
    print("figures written")
