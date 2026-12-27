"""Scoring and reports of the calibration blocks (RULES_V2.md, "Threshold", "Marks", "Scoring C4 in
the calibration blocks", "LEO-vetter (LEO), the second opinion", and changes 4 to 6).

    python score.py IA OUT --blocks BLOCKS                    the threshold
    python score.py IB OUT --blocks BLOCKS --threshold T      M1
    python score.py K OUT --blocks BLOCKS --threshold T       M2, split by RUWE
    python score.py EB OUT --blocks BLOCKS --threshold T      M3, Teff and window splits
    python score.py INJ OUT --blocks BLOCKS --threshold T     M4 and M5
    (I-r takes --half "sets the threshold" or --half "checks it")

Each writes results/v2/score_<block>.json and results/v2/report_<block>.md. Every table of the
outcome against LEO's result is in each report. Every interval for a mark is the 95% Wilson
interval. A record that ended in an error or a timeout is listed and left out of the counts.
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy import stats

import run
from lc import v1

THR_START = 7.1  # Threshold, step 1
FA_MAX = 3  # Threshold, step 3, and M1: at most 3 of 600
M2_MARK, M3_MARK, M4_MARK, M5_POINTS = 0.90, 0.05, 0.80, 15.0
SNR_M4 = 10.0  # M4 and M5 count injections at injected SNR 10 or more
D6_WINDOWS = ((12.74, 14.66), (25.48, 29.32))  # M5 and M1, the old D6 windows
PROT_FAST_D = 1.5  # lc.PROT_FAST_D, the fast-rotator limit of change 3
RUWE_MAX = 1.4  # V3's flag, for the K split by RUWE
TEFF_BINS = (0, 3900, 5200, 6000, 7500, 1e9)
RUN_BINS = ("2", "3-5", "6+")
P_BINS = (0.5, 1, 3, 10, 40.01)
SNR_BINS = (4, 7, 10, 15, 20.01)
OUT_DIR = os.path.join(run.ROOT, "results", "v2")


def wilson(k, n):
    if n == 0:
        return [None, None]
    ci = stats.binomtest(k, n).proportion_ci(confidence_level=0.95, method="wilson")
    return [float(ci.low), float(ci.high)]


def rate(k, n):
    return {"k": k, "n": n, "rate": k / n if n else None, "wilson95": wilson(k, n)}


def records(path, keys=None):
    """The last record of each entry (the file's own rule), split into good ones and errors."""
    last = run.last_records([json.loads(x) for x in open(path)])
    if keys is not None:
        last = {k: r for k, r in last.items() if k in keys}
    good = {k: r for k, r in last.items() if "error" not in r and "timeout" not in r}
    bad = [{"tic": r["tic"], "cat_period": r.get("cat_period"), "why": r.get("error") or r.get("timeout")}
           for k, r in last.items() if k not in good]
    return good, bad


def run_bin(rec):
    n = len(rec["run"])
    return "2" if n == 2 else "3-5" if n <= 5 else "6+"


def in_d6(P):
    return any(a <= P <= b for a, b in D6_WINDOWS)


def stat(sig):
    return sig.get("detection_stat")


def passes(sig, thr):
    """D1 to D4 and D7 at the threshold: detection_stat is None when D1, D4, D7 or the depth part
    of D3 fails, else the smallest of the D2, D3 and D3b SNRs (search.detection_stat)."""
    s = stat(sig)
    return s is not None and s >= thr


def fail_tests_pass(v, skip=()):
    """Every fail test passes and none is UNAVAILABLE (or PENDING), leaving out `skip`."""
    s = v["summary"]
    return not [x for x in s["fails"] + s["unavailable"] if x not in skip]


def leo_of(v):
    r = (v.get("leo") or {}).get("result")
    return r if r in ("PC", "FA", "FP") else (r or "none")


def no_c4_work(v):
    """Information only: no flag, V8 "pass" and no LEO disagreement, so C4 needs no review."""
    return not v["summary"]["flags"] and v["tests"].get("V8", {}).get("result") == "pass" \
        and leo_of(v) not in ("FA", "FP")


def leo_table(rows):
    """The outcome against LEO's result, with counts (RULES lines 190 and 191)."""
    t = {}
    for ours, leo in rows:
        t.setdefault(ours, {})
        t[ours][leo] = t[ours].get(leo, 0) + 1
    return t


# ------------------------------------------------------------------- threshold and M1

def star_stat(rec):
    v = [stat(s["signal"]) for s in rec.get("signals", []) if stat(s["signal"]) is not None]
    return max(v) if v else None


def threshold(recs):
    """Threshold, step 3: the lowest value of 7.1 or more at which at most 3 stars have a signal
    that passes. A star passes at T when its largest statistic is T or more, so T lies just above
    the 4th largest, rounded up to 0.01."""
    s = sorted((x for x in map(star_stat, recs.values()) if x is not None), reverse=True)
    if len(s) <= FA_MAX or s[FA_MAX] < THR_START:
        return THR_START
    t = np.floor(s[FA_MAX] * 100) / 100 + 0.01
    while sum(x >= t for x in s) > FA_MAX:  # rounding guard
        t += 0.01
    return round(float(t), 2)


def inverted(recs, thr):
    """Stars with a signal that passes at `thr`, by run length and in the old D6 windows, and LEO
    on those signals (RULES lines 183 to 185)."""
    hit = {k: r for k, r in recs.items() if (star_stat(r) or -1) >= thr}
    sigs = [s for r in hit.values() for s in r["signals"] if passes(s["signal"], thr)]
    by_bin = {b: rate(sum(run_bin(r) == b for r in hit.values()), sum(run_bin(r) == b for r in recs.values()))
              for b in RUN_BINS}
    return {"threshold": thr, "stars": len(recs), "false_alarm_stars": len(hit),
            "rate": rate(len(hit), len(recs)), "by_run_length": by_bin,
            "in_old_d6_windows": sum(any(in_d6(s["signal"]["period"]) for s in r["signals"]
                                         if passes(s["signal"], thr)) for r in hit.values()),
            "stars_passing": sorted(r["tic"] for r in hit.values()),
            "leo": leo_table(("passes detection", leo_of(s)) for s in sigs)}


def score_ia(recs):
    thr = threshold(recs)
    out = inverted(recs, thr)
    out["star_statistics_top10"] = sorted((x for x in map(star_stat, recs.values()) if x is not None),
                                          reverse=True)[:10]
    return out


def score_ib(recs, thr):
    out = inverted(recs, thr)
    out["M1"] = {"mark": f"at most {FA_MAX} of 600", "met": out["false_alarm_stars"] <= FA_MAX}
    return out


# ------------------------------------------------------------------- M2

def star_gaia_ruwe(rec):
    """Gaia DR3 RUWE of the star, found as V3 finds it (vetting.context): the TIC position from the
    first search sector's light-curve header, moved to 2016.0, and the nearest DR3 source within
    2 arcsec. None when no source matches or the file or the archive cannot be read."""
    import lc as L
    import vetting
    from astropy.io import fits
    try:
        h = fits.getheader(L.v1ffi.lc_path(rec["tic"], rec["run"][0]), 0)
        ra, dec = vetting.propagate(float(h["RA_OBJ"]), float(h["DEC_OBJ"]), vetting.num(h.get("PMRA")),
                                    vetting.num(h.get("PMDEC")), vetting.DR3_EPOCH - vetting.TIC_EPOCH)
        tg = vetting.target_gaia(vetting.gaia_cone(ra, dec))
    except Exception:  # noqa: BLE001  (report code: an unknown RUWE, never a crash)
        return None
    return None if tg is None or not np.isfinite(vetting.num(tg["ruwe"])) else float(vetting.num(tg["ruwe"]))


def ruwe_of(rec):
    """(RUWE, source) of the star: V3 of any vetted signal, else the Gaia DR3 catalogue found as V3
    finds it (from the star, not only from a vetted signal). (None, None) when
    neither gives one (bin "RUWE unknown")."""
    for _, v in run.vetted_items(rec):
        r = v["tests"].get("V3", {}).get("ruwe")
        if r is not None and np.isfinite(r):
            return float(r), "V3"
    r = star_gaia_ruwe(rec)
    return (r, "Gaia DR3 catalogue") if r is not None else (None, None)


K_REASONS = ("period range", "masked as rotation", "masked as a repeat", "found at 2P or P/2",
             "duration cap", "window", "cap of 3 signals used up", "6 searches used up",
             "search stopped early")


def k_not_found(rec, e, thr):
    """Every reason that applies to a planet whose period the search did not return, first the
    most direct one."""
    import lc as L
    P, l3 = e["cat_period"], rec.get("l3") or {}
    at = lambda x, f=(1,): v1.period_match(x, P, tol=0.01, factors=f)  # noqa: E731
    reps, sigs = l3.get("repeats", []), [s["signal"] for s in rec["signals"]]
    dur = (e.get("cat_duration_h") or 0) / 24
    why = []
    if not L.P_MIN <= P <= e.get("pmax_d", L.P_MAX):
        why.append("period range")
    if any(r.get("rotation") and at(r["period"]) for r in reps):
        why.append("masked as rotation")
    if any(not r.get("rotation") and at(r["period"]) for r in reps):
        why.append("masked as a repeat")
    if any(at(x["period"], (2, 0.5)) for x in sigs + reps):
        why.append("found at 2P or P/2")
    if l3.get("duration_cap_d") is not None and dur > l3["duration_cap_d"]:
        why.append("duration cap")
    if l3.get("window_d") is not None and dur and l3["window_d"] < 3 * dur:
        why.append("window")
    if len(sigs) >= 3:
        why.append("cap of 3 signals used up")
    elif len(sigs) + len(reps) >= 6:
        why.append("6 searches used up")
    else:
        why.append("search stopped early")
    return why


def k_group(rec, e, thr, cat):
    """The planet's group for the M2 breakdown."""
    match = [s for s in rec["signals"] if v1.period_match(s["signal"]["period"], e["cat_period"], tol=0.01, factors=(1,))]
    good = [s for s in match if passes(s["signal"], thr) and "tests" in s and fail_tests_pass(s, skip=("KO",))]
    if good:
        return "5 recovered", None
    if cat is None:
        return "no catalogue SNR", None
    if cat < thr:
        return "1 catalogue SNR below the threshold", None
    if not match:
        return "2 not found by the search", k_not_found(rec, e, thr)
    s = match[0]
    if not passes(s["signal"], thr):
        return "3 found, failed detection", list(s["signal"].get("detection_fails") or []) or [
            f"detection statistic {stat(s['signal'])} below {thr}"]
    if "tests" not in s:
        return "found, passes, not vetted", None
    t = s["tests"]
    return "4 found, rejected by vetting", {
        "tests": [x for x in s["summary"]["fails"] + s["summary"]["unavailable"] if x != "KO"],
        "RV": t.get("RV", {}).get("result"), "RV_why": t.get("RV", {}).get("why"),
        "V3_ruwe": t.get("V3", {}).get("ruwe")}


def score_k(recs, entries, thr):
    """M2: a planet is recovered by a signal at the catalogue period (within 1%) that passes D1 to
    D4 and D7 and every fail test except KO (RULES lines 57 and 58)."""
    rows = []
    for key, rec in recs.items():
        e = entries[key]
        match = [s for s in rec["signals"] if v1.period_match(s["signal"]["period"], e["cat_period"],
                                                             tol=0.01, factors=(1,))]
        good = [s for s in match if passes(s["signal"], thr) and "tests" in s and fail_tests_pass(s, skip=("KO",))]
        cs = rec.get("catalogue_snr") or {}
        cat = min(cs["snr_red"], cs["snr_null"]) if cs.get("result") == "info" else None
        ruwe, ruwe_src = ruwe_of(rec)
        group, why = k_group(rec, e, thr, cat)
        rows.append({"tic": rec["tic"], "toi": e.get("toi"), "cat_period": e["cat_period"],
                     "m_dwarf_host": bool(e.get("m_dwarf_host")), "recovered": bool(good),
                     "found": bool(match), "catalogue_snr": cat,
                     "why_not": None if good else ("below threshold" if cat is not None and cat < thr
                                                   else "missed" if cat is not None else "no catalogue SNR"),
                     "group": group, "why": why, "ruwe_source": ruwe_src,
                     "ruwe": ruwe, "ruwe_bin": "RUWE unknown" if ruwe is None else
                     f"RUWE above {RUWE_MAX}" if ruwe > RUWE_MAX else f"RUWE {RUWE_MAX} or less",
                     "no_c4_work": bool(good) and no_c4_work(good[0]),
                     "rv": (good or match or [{}])[0].get("tests", {}).get("RV", {}).get("result")})
    n, k = len(rows), sum(r["recovered"] for r in rows)
    sub = lambda f: rate(sum(r["recovered"] for r in rows if f(r)), sum(1 for r in rows if f(r)))  # noqa: E731
    above = [r for r in rows if r["catalogue_snr"] is not None and r["catalogue_snr"] >= thr]
    groups = {}
    for r in rows:
        groups.setdefault(r["group"], []).append(r)
    breakdown = {}
    for g in sorted(groups):
        rs = groups[g]
        d = {"planets": len(rs), "examples": [{x: r[x] for x in ("tic", "toi", "cat_period", "catalogue_snr", "why")}
                                               for r in rs[:3]]}
        if g.startswith("2"):
            d["first_reason"] = {w: sum(r["why"][0] == w for r in rs) for w in K_REASONS if any(r["why"][0] == w for r in rs)}
            d["any_reason"] = {w: sum(w in r["why"] for r in rs) for w in K_REASONS if any(w in r["why"] for r in rs)}
        if g.startswith("3"):
            c = {}
            for r in rs:
                for w in r["why"]:
                    c[w.split(" ")[0]] = c.get(w.split(" ")[0], 0) + 1
            d["d_rules"] = c
        if g.startswith("4"):
            c = {}
            for r in rs:
                for w in r["why"]["tests"]:
                    c[w] = c.get(w, 0) + 1
            d["tests"] = c
            d["rv_with_ruwe"] = [{"tic": r["tic"], "RV": r["why"]["RV"], "RV_why": r["why"]["RV_why"], "ruwe": r["ruwe"]}
                                 for r in rs]
        if g.startswith("5"):
            d["below_threshold_catalogue_snr"] = sum(r["catalogue_snr"] is not None and r["catalogue_snr"] < thr for r in rs)
        breakdown[g] = d
    return {"threshold": thr, "planets": n, "M2": dict(rate(k, n), mark="point score 90% or more",
                                                        met=n > 0 and k / n >= M2_MARK),
            "M2_catalogue_snr_at_threshold": rate(sum(r["recovered"] for r in above), len(above)),
            "breakdown": breakdown,
            "m_dwarf_hosts": sub(lambda r: r["m_dwarf_host"]),
            "by_ruwe": {b: sub(lambda r, b=b: r["ruwe_bin"] == b)
                        for b in (f"RUWE {RUWE_MAX} or less", f"RUWE above {RUWE_MAX}", "RUWE unknown")},
            "not_recovered": {w: sum(r["why_not"] == w for r in rows)
                              for w in ("below threshold", "missed", "no catalogue SNR")},
            "info_no_c4_work": rate(sum(r["no_c4_work"] for r in rows), k),
            "leo": leo_table((v["outcome"], leo_of(v)) for rec in recs.values() for _, v in run.vetted_items(rec)),
            "planets_table": rows}


# ------------------------------------------------------------------- M3

def teff_bins(teffs):
    edges = TEFF_BINS
    names = ["under 3,900 K", "3,900 to 5,200 K", "5,200 to 6,000 K", "6,000 to 7,500 K", "over 7,500 K"]
    out = {n: 0 for n in names}
    for t in teffs:
        for n, a, b in zip(names, edges[:-1], edges[1:]):
            if t is not None and a <= t < b:
                out[n] += 1
    return out


def score_eb(recs, entries, thr):
    """M3: at most 5% meet C1 to C4 with V1 and KO off and C4 counted as met; a second line counts
    C4 as not met when any flag or LEO disagreement is there (RULES lines 279 to 282)."""
    rows = []
    for key, rec in recs.items():
        e = entries[key]
        l3 = rec.get("l3") or {}
        vetted = [v for _, v in run.vetted_items(rec)]
        c13 = [v for v in vetted if passes(v["signal"], thr) and v["tests"].get("V8", {}).get("result") == "pass"
               and fail_tests_pass(v)]
        match = [s for s in rec["signals"] if passes(s["signal"], thr) and v1.period_match(
            s["signal"]["period"], e["eb_period"], tol=0.01, factors=(1, 2, 0.5))]  # found: passes detection
        fast = l3.get("duration_cap_d") is not None
        rows.append({"tic": rec["tic"], "teff": e.get("teff"), "eb_source": e.get("eb_source"),
                     "eb_period": e["eb_period"], "meets_c1_c4": bool(c13),
                     "meets_with_c4_strict": any(not v["summary"]["flags"] and leo_of(v) not in ("FA", "FP")
                                                 for v in c13),
                     "fast_window": fast, "prot_d": l3.get("prot_d"), "window_d": l3.get("window_d"),
                     "duration_cap_d": l3.get("duration_cap_d"), "found": bool(match),
                     "rejected": any(s.get("outcome") == "Rejected" for s in match)})
    n = len(rows)
    k = sum(r["meets_c1_c4"] for r in rows)
    split = {w: {"stars": sum(r["fast_window"] == f for r in rows),
                 "found": sum(r["found"] for r in rows if r["fast_window"] == f),
                 "rejected": sum(r["rejected"] for r in rows if r["fast_window"] == f),
                 "meet_c1_c4": sum(r["meets_c1_c4"] for r in rows if r["fast_window"] == f)}
             for w, f in (("fast-rotator window", True), ("other stars", False))}
    stop = [r for r in rows if r["fast_window"] and r["meets_c1_c4"]]
    return {"threshold": thr, "stars": n, "M3": dict(rate(k, n), mark="at most 5% meet C1 to C4",
                                                       met=n > 0 and k / n <= M3_MARK),
            "second_line_c4_strict": rate(sum(r["meets_with_c4_strict"] for r in rows), n),
            "teff": teff_bins(r["teff"] for r in rows),
            "teff_note": "M3 mostly measures stars hotter than the targets (RULES_V2.md change 6).",
            "window_split": split,
            "stop_fast_window_candidates": stop,
            "leo": leo_table((v["outcome"], leo_of(v)) for rec in recs.values() for _, v in run.vetted_items(rec)),
            "stars_table": rows}


# ------------------------------------------------------------------- M4 and M5

def score2(inj):
    """Score 2: Score 1 and every fail test except V9 and KO passes (RULES lines 285 to 287)."""
    v = inj.get("vet")
    return bool(inj.get("score1") and v and fail_tests_pass(v, skip=("V9", "KO")))


def score_inj(recs, thr):
    rows = []
    for rec in recs.values():
        for inj in rec["injections"]:
            d = inj["inj"]
            l3 = inj.get("l3") or {}
            cap = l3.get("duration_cap_d")
            rot = [x for x in l3.get("repeats", []) if x.get("rotation")]
            rows.append({"tic": rec["tic"], "run_bin": run_bin(rec), "period": d["period"], "snr": d["snr_target"],
                     "snr_flat": d.get("snr_flat", d["snr_target"]),
                         "fast_rotator": l3.get("prot_d") is not None and l3["prot_d"] < PROT_FAST_D,
                         "rotation_mask_used": bool(rot),
                         "lost_to_rotation_mask": not inj.get("score1") and any(
                             abs(x["period"] / d["period"] - 1) < 0.01 for x in rot),
                         "inside_grid": d.get("inside_grid", True), "score1": bool(inj.get("score1")),
                         "score2": score2(inj), "cut_by_cap": cap is not None and d["t14"] > cap,
                         "no_c4_work": score2(inj) and no_c4_work(inj["vet"])})
    left_out = [r for r in rows if not r["inside_grid"]]  # change 5
    rows = [r for r in rows if r["inside_grid"]]

    def marks(key):
        """M4 and M5 with the injected SNR on one scale (change 16: box-mean first, then flat-bottom)."""
        hi_ = [r for r in rows if r[key] >= SNR_M4]
        k_ = sum(r["score2"] for r in hi_)
        ins = [r for r in hi_ if in_d6(r["period"])]
        out = [r for r in hi_ if not in_d6(r["period"])]
        ri_, ro_ = rate(sum(r["score2"] for r in ins), len(ins)), rate(sum(r["score2"] for r in out), len(out))
        diff_ = None if not ins or not out else 100 * (ri_["rate"] - ro_["rate"])
        return hi_, k_, {"M4": dict(rate(k_, len(hi_)), mark="Score 2 of 80% or more at injected SNR 10 or more",
                                    met=bool(hi_) and k_ / len(hi_) >= M4_MARK),
                         "score1_snr10": rate(sum(r["score1"] for r in hi_), len(hi_)),
                         "M5": {"inside_old_d6": ri_, "outside": ro_, "difference_points": diff_,
                                "mark": "within 15 points", "met": diff_ is not None and abs(diff_) <= M5_POINTS}}
    hi, k2, box_marks = marks("snr")
    _, _, flat_marks = marks("snr_flat")

    def by(key, edges):
        return {f"{a} to {b}": rate(sum(r["score2"] for r in rows if a <= r[key] < b),
                                    sum(1 for r in rows if a <= r[key] < b)) for a, b in zip(edges[:-1], edges[1:])}
    return {"threshold": thr, "injections": len(rows), "left_out_outside_grid": len(left_out),
            "snr_scale": "box-mean depth (change 16); flat-bottom below" if all(
                "snr_flat" in i["inj"] for rec in recs.values() for i in rec["injections"]) else
                "records from before change 16: both scales hold the flat-bottom SNR",
            **box_marks,
            "flat_bottom_scale": flat_marks,
            "by_period": by("period", P_BINS), "by_snr": by("snr", SNR_BINS),
            "by_run_length": {b: rate(sum(r["score2"] for r in rows if r["run_bin"] == b),
                                      sum(1 for r in rows if r["run_bin"] == b)) for b in RUN_BINS},
            "fast_window_duration_lost": rate(sum(r["score2"] for r in rows if r["cut_by_cap"]),
                                              sum(r["cut_by_cap"] for r in rows)),
            # recovery split by rotation
            "rotation_split": {
                "P_rot under 1.5 d": rate(sum(r["score2"] for r in hi if r["fast_rotator"]),
                                          sum(r["fast_rotator"] for r in hi)),
                "a rotation mask used": rate(sum(r["score2"] for r in hi if r["rotation_mask_used"]),
                                             sum(r["rotation_mask_used"] for r in hi)),
                "other stars": rate(sum(r["score2"] for r in hi if not r["fast_rotator"] and not r["rotation_mask_used"]),
                                    sum(1 for r in hi if not r["fast_rotator"] and not r["rotation_mask_used"])),
                "lost to a rotation mask": sum(r["lost_to_rotation_mask"] for r in rows),
                "note": "Score 2 at injected SNR 10 or more; lost to a rotation mask counts every SNR"},
            "info_no_c4_work": rate(sum(r["no_c4_work"] for r in hi), k2),
            "leo": leo_table((v["outcome"], leo_of(v)) for rec in recs.values() for _, v in run.vetted_items(rec))}


# ------------------------------------------------------------------- RV check

def rv_check(recs):
    """A star with DR4 epochs must never get RV NO DATA. Lists
    every vetted signal whose star has epoch rows in the batch step's replies and RV NO DATA, and
    counts the signals the check could not see (no `dr4_rv_rows`, as when the batch query failed)."""
    cases, unseen = [], 0
    for rec in recs.values():
        for _, v in run.vetted_items(rec):
            c = v["tests"].get("context", {})
            rv = v["tests"].get("RV", {})
            if "dr4_rv_rows" not in c:
                unseen += 1
            elif c["dr4_rv_rows"] and rv.get("result") == "NO DATA":
                cases.append({"tic": rec["tic"], "period": v["signal"]["period"], "dr4": c.get("dr4"),
                              "epoch_rows": c["dr4_rv_rows"], "rv_detail": rv.get("detail")})
    # RULES line 133's "No DR4 epochs" reads as "no valid DR4 epochs", so a star
    # whose epochs are all invalid is an exception, not a case
    exc = [c for c in cases if c["rv_detail"] == "0 valid epochs"]
    return {"stars_with_epochs_and_rv_no_data": [c for c in cases if c not in exc],
            "no_valid_epochs_exceptions": exc, "signals_not_checked": unseen}


# ------------------------------------------------------------------- report

def markdown(block, res, bad):
    lines = [f"# Score of {block}", "", f"Threshold {res.get('threshold')}. Errors and timeouts left out: {len(bad)}.", ""]
    for k, v in res.items():
        if k in ("planets_table", "stars_table", "leo", "rv_check", "breakdown"):
            continue
        lines.append(f"- **{k}:** {json.dumps(v, default=str)}")
    cols = ("PC", "FA", "FP", "UNAVAILABLE", "NO DATA", "none")
    lines += ["", "## Outcome against LEO", "", "| Outcome | " + " | ".join(cols) + " |",
              "|---" * (len(cols) + 1) + "|"]
    for ours, row in sorted(res.get("leo", {}).items()):
        lines.append(f"| {ours} | " + " | ".join(str(row.get(x, 0)) for x in cols) + " |")
    if "breakdown" in res:
        lines += ["", "## M2 breakdown", ""]
        for g, d in res["breakdown"].items():
            extra = {x: y for x, y in d.items() if x not in ("planets", "examples")}
            lines.append(f"- **{g}:** {d['planets']}" + (f". {json.dumps(extra, default=str)}" if extra else ""))
            for ex in d["examples"]:
                lines.append(f"  - TIC {ex['tic']} (TOI {ex['toi']}), P {ex['cat_period']:.4f} d, catalogue SNR "
                             f"{ex['catalogue_snr'] if ex['catalogue_snr'] is None else round(ex['catalogue_snr'], 1)}: "
                             f"{json.dumps(ex['why'], default=str)}")
    if "rv_check" in res:
        rc = res["rv_check"]
        lines += ["", "## RV check: stars with DR4 epochs that got RV NO DATA", "",
                  f"Cases: {len(rc['stars_with_epochs_and_rv_no_data'])}. "
                  f"Signals not checked: {rc['signals_not_checked']}.", ""]
        lines += [f"- TIC {c['tic']} P {c['period']:.4f} d: {c['epoch_rows']} epoch rows, {c['rv_detail']}"
                  for c in rc["stars_with_epochs_and_rv_no_data"]]
        exc = rc.get("no_valid_epochs_exceptions", [])
        lines += ["", f"\"No valid epochs\" exceptions (RV NO DATA is right): {len(exc)}.", ""]
        lines += [f"- TIC {c['tic']} P {c['period']:.4f} d: {c['epoch_rows']} epoch rows, no valid epochs" for c in exc]
    if bad:
        lines += ["", "## Errors and timeouts", ""] + [f"- TIC {b['tic']} {b.get('cat_period') or ''}: {b['why']}" for b in bad]
    return "\n".join(lines) + "\n"


def search_stops(recs):
    """The searches stopped because the masks left too few points (each injection run of
    INJ counts on its own), with the TICs."""
    tics = [r["tic"] for r in recs.values() for l3 in ([i.get("l3") or {} for i in r["injections"]]
                                                      if "injections" in r else [r.get("l3") or {}])
            if l3.get("search_stopped")]
    return {"searches": len(tics), "stars": sorted(set(tics))}


def score(block, out_path, blocks_file, thr=None, half=None, out_dir=OUT_DIR):
    bl = json.load(open(blocks_file))
    entries_list = bl["blocks"][block]
    if half:
        a, z = bl["i_r_halves"][half]
        entries_list = entries_list[a:z]
    entries = {run.rec_key(e): e for e in entries_list}
    recs, bad = records(out_path, set(entries))
    kind = run.BLOCK_KIND[block]
    if kind == "inverted":
        res = score_ia(recs) if thr is None else score_ib(recs, thr)
    elif thr is None:
        raise SystemExit("give --threshold, the value IA set")
    elif kind == "known":
        res = score_k(recs, entries, thr)
    elif kind == "eb":
        res = score_eb(recs, entries, thr)
    elif kind == "injection":
        res = score_inj(recs, thr)
    else:
        raise SystemExit(f"{block} has no mark")
    if kind != "inverted":
        res["rv_check"] = rv_check(recs)
    res["search_stopped_too_few_points"] = search_stops(recs)
    res["missing_records"] = len(entries) - len(recs) - len(bad)
    res["errors"] = bad
    name = block + (f" ({half})" if half else "")
    tag = name.replace(" ", "_").replace("(", "").replace(")", "")
    os.makedirs(out_dir, exist_ok=True)
    json.dump(res, open(os.path.join(out_dir, f"score_{tag}.json"), "w"), indent=1, default=str)
    open(os.path.join(out_dir, f"report_{tag}.md"), "w").write(markdown(name, res, bad))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("block")
    ap.add_argument("out")
    ap.add_argument("--blocks", default=os.path.join(run.ROOT, "results", "v2_blocks.json"))
    ap.add_argument("--threshold", type=float)
    ap.add_argument("--half", choices=("sets the threshold", "checks it"))
    a = ap.parse_args()
    r = score(a.block, a.out, a.blocks, a.threshold, a.half)
    print(json.dumps({k: v for k, v in r.items() if k not in ("planets_table", "stars_table")}, default=str)[:3000])


if __name__ == "__main__":
    sys.exit(main())
