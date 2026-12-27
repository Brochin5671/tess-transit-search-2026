"""Run TRICERATOPS on one signal. Runs in vetters/triceratops/ with its own Python.

Usage: python -I tr_run.py <input.json> <output.json>
TRICERATOPS is called unchanged. Its FPP and NFPP are information only (RULES_V2.md, TR).
N stays at the TRICERATOPS default. parallel=True uses every core.

The blended-star scenarios need a field-star population. TRICERATOPS 1.1.0 gets it from a Gaia DR3
query (background_population_source "gaia", the default) and gives None, with no message, when the
query fails, returns no stars or gives stars it cannot characterize. An FPP without those scenarios
is never recorded. On None, the same cone is counted once more. A count of 0 is a valid empty
field, and TR runs. A count above 0 means the two calls disagree: UNAVAILABLE, "background query
inconsistent". A failed count: UNAVAILABLE with its error.

TRICERATOPS also gives a meaningless FPP when the target's TIC row lacks mass, radius, Teff or
parallax (it prints a message and stops, and every scenario gets equal weight), or when it marks
the result FPP_degenerate. Both give UNAVAILABLE with no FPP.
Each UNAVAILABLE carries a cause and a cause class: "final" when a retry cannot change it,
"retryable" for network causes.
"""
import inspect
import json
import os
import sys
import time
from importlib.metadata import version

import numpy as np
from triceratops import funcs
from triceratops.triceratops import target


def gaia_count(ra, dec):
    """Stars in the field that `funcs.query_gaia_background` queries, with its own defaults."""
    from astroquery.gaia import Gaia
    p = inspect.signature(funcs.query_gaia_background).parameters
    field, mag = p["field"].default, p["mag_limit"].default
    adql = ("SELECT COUNT(*) AS n FROM gaiadr3.gaia_source "
            "WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {0}, {1}, {2})) "
            "AND phot_g_mean_mag < {3}".format(ra, dec, np.sqrt(field / np.pi), mag))
    return int(Gaia.launch_job(adql, verbose=False).get_results()["n"][0])


STELLAR = ("mass", "rad", "Teff", "plx")  # the target values calc_probs needs


def missing_stellar(tr):
    """The STELLAR values the target's row (the first row of tr.stars) lacks."""
    row = tr.stars.iloc[0]
    out = []
    for k in STELLAR:
        try:
            if not np.isfinite(float(row[k])):
                out.append(k)
        except (KeyError, TypeError, ValueError):
            out.append(k)
    return out


def unavailable(cause, cls, detail, **extra):
    return {"version": version("triceratops"), "result": "UNAVAILABLE", "cause": cause,
            "cause_class": cls, "detail": detail, **extra}


def background(tr):
    """(record fields, None) when the field-star population is known, or (None, reason)."""
    src = tr.background_population_source
    fname = tr.trilegal_fname
    if isinstance(fname, str) and os.path.exists(fname):
        with open(fname) as fh:
            n = sum(1 for _ in fh) - 1
        return {"background_source": src, "background_stars": n}, None
    try:
        n = gaia_count(float(tr.stars["ra"].values[0]), float(tr.stars["dec"].values[0]))
    except Exception as e:
        return None, (f"{src} field-star query failed in TRICERATOPS, and a second query failed: "
                      f"{type(e).__name__}: {e}")[:500]
    if n == 0:
        return {"background_source": src, "background_stars": 0}, None
    return None, (f"background query inconsistent: TRICERATOPS got no {src} field stars, a second "
                  f"query counts {n}, so its own query likely failed")


def main(inp, out):
    d = json.load(open(inp))
    t0 = time.time()  # setup: TIC query, TESScut pixels and the field-star query (network)
    tr = target(ID=int(d["tic"]), sectors=np.array(d["sectors"]), search_radius=10,
                lightkurve_cache_dir=d["cache_dir"])
    bg, why = background(tr)
    setup_s = round(time.time() - t0, 1)
    if why:
        json.dump(unavailable("field-star query", "retryable", why, setup_s=setup_s,
                              background_source=tr.background_population_source), open(out, "w"))
        return
    miss = missing_stellar(tr)
    if miss:
        json.dump(unavailable("missing stellar parameter", "final",
                              f"the target's TIC row lacks {', '.join(miss)}, so TRICERATOPS cannot "
                              f"validate it", setup_s=setup_s, **bg), open(out, "w"))
        return
    t1 = time.time()  # compute
    aps = [np.array(a) for a in d["apertures"]]
    tr.calc_depths(tdepth=float(d["depth"]), all_ap_pixels=aps)

    def probs():
        tr.calc_probs(time=np.array(d["time"]), flux_0=np.array(d["flux"]),
                      flux_err_0=float(d["flux_err"]), P_orb=float(d["period"]),
                      exptime=float(d["exptime_d"]), parallel=True, verbose=0)
    if d.get("seeds"):  # a candidate: one run per seed on the same target
        runs = []
        for s in d["seeds"]:
            np.random.seed(int(s))  # TRICERATOPS draws from NumPy's global generator
            probs()
            deg = bool(getattr(tr, "FPP_degenerate", False))
            runs.append({"seed": int(s), "FPP": None if deg else float(tr.FPP),
                         "NFPP": None if deg else float(tr.NFPP), "degenerate": deg})
        ok = [x for x in runs if not x["degenerate"]]
        if not ok:
            json.dump(unavailable("degenerate", "final", "TRICERATOPS marks every seed FPP_degenerate",
                                  setup_s=setup_s, compute_s=round(time.time() - t1, 1), seeds=runs, **bg),
                      open(out, "w"))
            return
        json.dump({"version": version("triceratops"), "result": "info", **bg,
                   "FPP": float(np.median([x["FPP"] for x in ok])),
                   "NFPP": float(np.median([x["NFPP"] for x in ok])), "seeds": ok,
                   "seeds_degenerate": [x["seed"] for x in runs if x["degenerate"]],
                   "setup_s": setup_s, "compute_s": round(time.time() - t1, 1)}, open(out, "w"))
        return
    probs()
    if getattr(tr, "FPP_degenerate", False):
        json.dump(unavailable("degenerate", "final", "TRICERATOPS marks the result FPP_degenerate "
                              "(every scenario log-evidence -inf, or NaN)", setup_s=setup_s,
                              compute_s=round(time.time() - t1, 1), **bg), open(out, "w"))
        return
    json.dump({"version": version("triceratops"), "result": "info", **bg, "FPP": float(tr.FPP),
               "NFPP": float(tr.NFPP), "setup_s": setup_s, "compute_s": round(time.time() - t1, 1)},
              open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:3])
