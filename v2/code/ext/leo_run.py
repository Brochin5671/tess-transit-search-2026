"""Run LEO-vetter (flux tests only) on one signal. Runs in vetters/leo/ with its own Python.

Usage: python -I leo_run.py <input.npz> <star.json> <output.json>
LEO-vetter is called unchanged (Kunimoto et al. 2025, AJ 170, 280).
"""
import json
import sys
from importlib.metadata import version

import numpy as np
from leo_vetter.main import TCELightCurve
from leo_vetter.stellar import quadratic_ldc
from leo_vetter.thresholds import check_thresholds


def plain(v):
    try:
        v = float(v)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return str(v)


def main(inp, star_json, out):
    d = np.load(inp)
    star = json.load(open(star_json))
    u1, u2 = quadratic_ldc(star["Teff"], star["logg"])
    star["u1"], star["u2"] = float(u1), float(u2)
    tlc = TCELightCurve(int(d["tic"]), d["time"], d["raw"], d["flux"], d["flux_err"],
                        float(d["per"]), float(d["epo"]), float(d["dur"]))
    tlc.compute_flux_metrics(star, verbose=False)
    fa = bool(check_thresholds(tlc.metrics, "FA"))
    fp = bool(check_thresholds(tlc.metrics, "FP"))
    res = {"version": version("leo-vetter"), "FA": fa, "FP": fp,
           "result": "FA" if fa else "FP" if fp else "PC",
           "metrics": {k: plain(v) for k, v in tlc.metrics.items()}}
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:4])
