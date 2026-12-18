"""Run one sample: known, fp, inject, invert or search. See RULES.md.

    uv run python run.py known
"""
import argparse
import json
import multiprocessing as mp
import os
import traceback

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figures  # noqa: E402
import lib  # noqa: E402

ROOT = lib.ROOT
SEED = 20261214
KNOWN = ("known", "known_b", "known_c", "fp")
INVERT = ("invert", "invert_b", "invert_c", "invert_d", "invert_e")
SEARCH = ("search", "search_b")
INJECT = ("inject", "inject_b")
SIZE = {**{m: 30 for m in KNOWN}, **{m: 300 for m in INVERT + SEARCH + INJECT}}
LIST = {**{m: "targets_known.csv" for m in KNOWN}, "fp": "targets_fp.csv",
        **{m: "targets_search.csv" for m in INVERT + SEARCH + INJECT}}
# a fresh set starts after every row its earlier set used, so the two never overlap
AFTER = {"invert_b": "invert", "invert_c": "invert_b", "known_b": "known",
         "known_c": "known_b", "invert_d": "invert_c", "invert_e": "invert_d",
         "search_b": "invert_e", "inject_b": "search_b"}
R_MAX = 3.0  # solar radii; change 13
TCE = None
TOI_TICS = None


def init():
    global TCE, TOI_TICS
    TCE = pd.read_csv(os.path.join(ROOT, "data", "catalogs", "spoc_tce_all.csv.gz"))
    toi = pd.read_csv(os.path.join(ROOT, "data", "catalogs", "exofop_toi.csv"))
    TOI_TICS = set(toi["TIC ID"])


def clean(d):
    out = {}
    for k, v in d.items():
        if k.startswith("_"):
            continue
        if isinstance(v, dict):
            v = clean(v)
        elif isinstance(v, (np.floating, np.integer)):
            v = v.item()
        elif isinstance(v, np.ndarray):
            v = v.tolist()
        out[k] = v
    return out


def finish(star, sigs):
    """Pipeline comparison and verdicts for each signal."""
    for r in sigs:
        snr1 = r["snr_red"] / np.sqrt(len(star["search_sectors"]))
        r.update(lib.pipeline_check(star["tic"], r["period"], star["search_sectors"], snr1,
                                    TCE, star["tic"] in TOI_TICS))
        r["vet_fails"], r["flags"] = lib.vetting_verdict(r)
        if r["detection_fails"]:
            r["outcome"] = "rejected: " + "; ".join(r["detection_fails"])
        elif r["vet_fails"]:
            r["outcome"] = "rejected: " + "; ".join(r["vet_fails"])
        elif r["pipeline_conflict"]:
            r["outcome"] = "rejected: " + r["pipeline"]
        else:
            r["outcome"] = "flagged" if r["flags"] else "candidate"


def job(args):
    mode, row = args
    tic = int(row["TIC ID"])
    try:
        star = lib.load_star(tic)
        if star is None:
            return {"tic": tic, "skip": "no hold-out sector"}
        if mode in INJECT + INVERT + SEARCH:
            R = star["meta"].get("RADIUS")
            if R is None or not float(R) <= R_MAX:
                return {"tic": tic, "skip": f"TIC radius {R} missing or above {R_MAX}"}
        base = {"tic": tic, "search_sectors": star["search_sectors"],
                "holdout_sector": star["holdout_sector"], "meta": star["meta"]}
        if mode in KNOWN:
            return {**base, **known_job(mode, star, row)}
        if mode in INVERT:
            sigs = lib.analyse(star, flux_transform=lambda fl: 2 - fl, run_tls=False)
            return {**base, "signals": [clean(r) for r in sigs],
                    "any_pass_d1_d4": any(not r["detection_fails"] for r in sigs)}
        if mode == "inject":
            return {**base, **inject_job(star)}
        if mode == "inject_b":
            return {**base, **inject_b_job(star)}
        if mode in SEARCH:
            sigs = lib.analyse(star)
            finish(star, sigs)
            for i, r in enumerate(sigs):
                if not r["detection_fails"]:
                    try:  # a figure that fails must not discard the star's results
                        figures.sheet(star, r, f"TIC {tic} signal {i + 1}: {r['outcome']}",
                                      os.path.join(ROOT, "figures", mode, f"TIC{tic}_s{i + 1}.png"))
                    except Exception as e:
                        r["figure_error"] = repr(e)
            return {**base, "signals": [clean(r) for r in sigs]}
    except Exception as e:
        return {"tic": tic, "error": repr(e), "trace": traceback.format_exc()[-1500:]}


def known_job(mode, star, row):
    P = float(row["Period (days)"])
    t0 = float(row["Epoch (BJD)"]) - 2457000
    dur = float(row["Duration (hours)"]) / 24
    sigs = lib.analyse(star)
    finish(star, sigs)
    # catalogue ephemeris on the same data: the expected SNR
    raw = star["search_stitched"]
    flat = lib.flatten(raw, lib.WINDOW_FACTOR * dur,
                       mask=lib.in_transit(raw.time.value, P, t0, dur, scale=lib.mask_scale(P, dur)))
    cat = lib.measure_signal(star, flat, P, t0, dur, np.zeros(len(flat), bool))
    match = next((i for i, r in enumerate(sigs)
                  if lib.period_match(r["period"], P, tol=0.01, factors=(1,))), None)
    harm = next((i for i, r in enumerate(sigs)
                 if lib.period_match(r["period"], P, tol=0.01, factors=(2, 0.5, 3, 1 / 3))), None)
    show = match if match is not None else (harm if harm is not None else 0)
    r = sigs[show]
    label = (f"TOI-{row['TOI']} ({row['TFOPWG Disposition']}): catalogue P {P:.5f} d, "
             f"depth {row['Depth (ppm)']:.0f} ppm, expected SNR {cat['snr_red']:.1f}")
    figures.sheet(star, r, f"TIC {star['tic']}, TOI-{row['TOI']}, signal {show + 1}: {r['outcome']}",
                  os.path.join(ROOT, "figures", mode, f"TOI-{row['TOI']}.png"), catalogue=label)
    return {"toi": str(row["TOI"]), "disp": row["TFOPWG Disposition"], "cat_period": P,
            "cat_depth_ppm": float(row["Depth (ppm)"]), "expected_snr": cat["snr_red"],
            "match": match, "harmonic": harm, "signals": [clean(x) for x in sigs]}


def inject_job(star):
    rng = np.random.default_rng(SEED + star["tic"])
    t = lib.stitch(star["search"]).time.value
    return inject_one(star, rng, 1.0, min(15.0, (t.max() - t.min()) / 3))


def inject_b_job(star):
    """Injection test of the final method: one transit at 0.7 d to the longest period the
    search tries, and a second at 11 to 16 d when the search reaches 16 d."""
    rng = np.random.default_rng(SEED + star["tic"])
    t = lib.stitch(star["search"]).time.value
    pmax = min(lib.P_MAX, (t.max() - t.min()) / 3)  # as in lib.analyse
    out = [inject_one(star, rng, 0.7, pmax)]
    if pmax >= 16.0:
        out.append(inject_one(star, rng, 11.0, 16.0, log=False))
    return {"injections": out}


def draw_injection(star, rng, p_lo, p_hi, log=True):
    """Draw one transit, log-uniform or uniform in period, with at least 3 full transits in the
    search data if 100 tries allow. Returns its parameters and the flux model."""
    raw = lib.stitch(star["search"])
    t = raw.time.value
    flat = lib.flatten(raw, 1.0)
    sw = np.std(lib.vals(flat.flux))
    cad = np.median(np.diff(t))
    rho = lib.tic_density(star["meta"]) or 1.41
    for _ in range(100):
        if log:
            P = float(np.exp(rng.uniform(np.log(p_lo), np.log(p_hi))))
        else:
            P = float(rng.uniform(p_lo, p_hi))
        t0 = float(t.min() + rng.uniform(0, P))
        b = float(rng.uniform(0, 0.8))
        t14 = 13 / 24 * (P / 365.25) ** (1 / 3) * (1.41 / rho) ** (1 / 3) * np.sqrt(1 - b ** 2)
        eps, _, n = lib.box_depths(t, np.ones_like(t), P, t0, t14)
        if (n >= 0.5 * t14 / cad).sum() >= 3:
            break
    n_in = n[n >= 0.5 * t14 / cad].sum()
    snr_target = float(rng.uniform(4, 20))
    depth = snr_target * sw / np.sqrt(n_in)
    frac = float(np.clip(np.sqrt(depth) / (1 - b ** 2), 0.02, 0.45))

    def model(tt):
        return lib.trapezoid(lib.phase_time(tt, P, t0), 0.0, depth, t14, frac)

    inj = {"period": P, "t0": t0, "t14": t14, "depth": depth, "b": b,
           "snr_target": snr_target, "full_transits": int((n >= 0.5 * t14 / cad).sum())}
    return inj, model


def recovered(sigs, inj):
    """Index of the first signal at the injected period (within 1%) and phase, or None."""
    for i, r in enumerate(sigs):
        if lib.period_match(r["period"], inj["period"], tol=0.01, factors=(1,)) and \
                abs(lib.phase_time(r["t0"], inj["period"], inj["t0"])) < inj["t14"]:
            return i
    return None


def inject_one(star, rng, p_lo, p_hi, log=True):
    """Inject one transit, log-uniform or uniform in period, and search for it."""
    inj, model = draw_injection(star, rng, p_lo, p_hi, log)
    sigs = lib.analyse(star, inject=model)
    rec = recovered(sigs, inj)
    return {"inj": inj, "recovered_index": rec,
            "recovered_d1_d5": rec is not None and not sigs[rec]["detection_fails"],
            "signals": [clean(r) for r in sigs]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=list(SIZE))
    ap.add_argument("--procs", type=int, default=16)
    ap.add_argument("--fresh", action="store_true",
                    help="start over; use this whenever the code has changed")
    a = ap.parse_args()
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    os.makedirs(os.path.join(ROOT, "figures", a.mode), exist_ok=True)
    rows = pd.read_csv(os.path.join(ROOT, LIST[a.mode])).to_dict("records")
    if a.mode in AFTER:
        prev = os.path.join(ROOT, "results", f"{AFTER[a.mode]}.jsonl")
        used = {json.loads(x)["tic"] for x in open(prev)}
        last = max(i for i, r in enumerate(rows) if int(r["TIC ID"]) in used)
        rows = rows[last + 1:]
    out = os.path.join(ROOT, "results", f"{a.mode}.jsonl")
    size = SIZE[a.mode]
    order = {int(r["TIC ID"]): i for i, r in enumerate(rows)}  # list position of each star
    # resume: keep every complete result already on disk, except errors, which are tried again
    done = []
    if os.path.exists(out) and not a.fresh:
        for line in open(out):
            try:
                d = json.loads(line)
            except ValueError:
                continue  # a line cut off by the interruption
            if "error" not in d:
                done.append(d)
    done_tics = {d["tic"] for d in done}
    last_done = max((order[d["tic"]] for d in done), default=-1)
    kept = sum("skip" not in d for d in done)
    todo = [r for r in rows if int(r["TIC ID"]) not in done_tics]  # errors first, in list order
    retries = sum(order[int(r["TIC ID"])] < last_done for r in todo)
    if done:
        print(a.mode, "resuming:", len(done), "rows on disk,", kept, "kept,", retries,
              "errors to try again", flush=True)
    new = []
    if kept < size or retries:
        with mp.Pool(a.procs, initializer=init, maxtasksperchild=10) as pool, \
                open(out, "w") as fh:
            for d in done:
                fh.write(json.dumps(d) + "\n")
            for res in pool.imap(job, [(a.mode, r) for r in todo]):
                fh.write(json.dumps(res, default=lambda o: o.item() if hasattr(o, "item")
                                    else str(o)) + "\n")
                fh.flush()
                new.append(res)
                if "skip" not in res and "error" not in res:
                    kept += 1
                if "error" in res:
                    print("error", res["tic"], res["error"], flush=True)
                # stop once the sample is full and every earlier error has been tried again
                if kept >= size and order[res["tic"]] > last_done:
                    pool.terminate()
                    break
    # the sample: rows in list order, up to and including the size-th valid star
    sample, n = [], 0
    for d in sorted(done + new, key=lambda d: order[d["tic"]]):
        sample.append(d)
        n += "skip" not in d and "error" not in d
        if n >= size:
            break
    with open(out, "w") as fh:
        for d in sample:
            fh.write(json.dumps(d, default=lambda o: o.item() if hasattr(o, "item") else str(o)) + "\n")
    errs = sum("error" in d for d in sample)
    print(a.mode, "kept", n, "of", size, "| rows", len(sample), "| errors", errs, flush=True)

if __name__ == "__main__":
    main()
