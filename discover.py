"""Run one block of RULES_DISCOVERY.md and score it, or crash-test this runner on the pilot stars.

    uv run python discover.py run IA --confirm IA      run a block (results/discovery/IA.jsonl)
    uv run python discover.py threshold IA             pool threshold from block IA or IC
    uv run python discover.py check IB                 false alarms of block IB or ID
    uv run python discover.py score-inj INJ-A          both injection scores of INJ-A or INJ-B
    uv run python discover.py score-eb EB              EB stars ending as candidates (mark 5%)
    uv run python discover.py score-k K-A              known planets recovered (mark 90%)
    uv run python discover.py pilot                    crash test on pilot stars only

A reserved block (name ending in -r) runs only with --change-round, after a change round.
"""
import argparse
import json
import math
import multiprocessing as mp
import os
import time
import traceback

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from concurrent.futures import ThreadPoolExecutor  # noqa: E402

import catalogs  # noqa: E402
import ffi  # noqa: E402
import lib  # noqa: E402
import run  # noqa: E402
import vet  # noqa: E402
from fresh_report import fmt  # noqa: E402

ROOT = lib.ROOT
BLOCKS = os.path.join(ROOT, "results", "discovery_blocks.json")
OUT_DIR = os.path.join(ROOT, "results", "discovery")
ROUND_DIR = os.path.join(ROOT, "results", "discovery_round")  # the change round of 2026-12-17
PILOT_DIR = os.path.join(ROOT, "results", "discovery_pilot")
SEED = 20261216
P_MAX = {"A": 20.0, "B": 40.0}
PROCS = 10  # measured: about 300 to 450 MB per worker with the shared catalogues
CTX, SECTORS = None, None


def kind(block):
    b = block.removesuffix("-r")
    if b in ("IA", "IB", "IC", "ID"):
        return "inverted"
    if b.startswith("INJ-"):
        return "injection"
    if b == "EB":
        return "eb"
    if b.startswith("K-"):
        return "known"
    if b.startswith("SEARCH-"):
        return "search"
    raise SystemExit(f"unknown block {block}")


def threshold(pool, out_dir):
    p = os.path.join(out_dir, f"threshold_{pool}.json")
    if not os.path.exists(p):
        raise SystemExit(f"no threshold for pool {pool}: run 'threshold' on block "
                         f"{'IA' if pool == 'A' else 'IC'} first")
    return json.load(open(p))["threshold"]


def dump(d):
    return json.dumps(d, default=lambda o: o.item() if hasattr(o, "item") else str(o))


# ------------------------------------------------------------------- one star

def init(sectors):
    global CTX, SECTORS
    CTX = vet.context()
    SECTORS = sectors


def vetted(star, r, thr, skip=(), inject=None):
    """Score the signal at the pool threshold; vet it only if it passes detection."""
    lib.rescore(r, thr)
    out = {"signal": run.clean(r)}
    if not r["detection_fails"]:
        v = vet.vet(star, r, CTX, SECTORS[star["tic"]], skip=skip, inject=inject)
        out["vet"] = v
    return out


def expected_snr(star, P, t0, dur):
    """Catalogue ephemeris on the search data, as run.known_job: the expected SNR."""
    raw = star["search_stitched"]
    flat = lib.flatten(raw, lib.WINDOW_FACTOR * dur,
                       mask=lib.in_transit(raw.time.value, P, t0, dur, scale=lib.mask_scale(P, dur)))
    return float(lib.measure_signal(star, flat, P, t0, dur, np.zeros(len(flat), bool))["snr_red"])


def job(args):
    knd, s, thr = args
    tic, pool = s["tic"], s["pool"]
    base = {"tic": tic, "pool": pool, "run": s["run"], "hold": s["hold"]}
    try:
        star = ffi.load_star(tic, s["run"], s["hold"])
        pmax = P_MAX[pool]
        if knd == "inverted":
            sigs = lib.analyse(star, flux_transform=lambda fl: 2 - fl, run_tls=False, p_max=pmax)
            return {**base, "signals": [run.clean(r) for r in sigs]}
        if knd == "injection":
            return {**base, "injections": injections(star, pool, pmax, thr)}
        sigs = lib.analyse(star, p_max=pmax)
        res = [vetted(star, r, thr, skip=("V1",) if knd == "eb" else ()) for r in sigs]
        out = {**base, "signals": res}
        if knd == "known":
            P, t0, dur = s["cat_period"], s["cat_epoch_btjd"], s["cat_duration_h"] / 24
            out["expected_snr"] = expected_snr(star, P, t0, dur)
            out["match"] = next((i for i, r in enumerate(sigs)
                                 if lib.period_match(r["period"], P, tol=0.01, factors=(1,))), None)
        return out
    except Exception as e:
        return {**base, "error": repr(e), "trace": traceback.format_exc()[-1500:]}


def injections(star, pool, pmax, thr):
    """Pool A: one transit, log-uniform from 0.7 d to the longest period searched. Pool B: also
    a second, uniform from 11 to 40 d. Each goes into the search, hold-out and QLP light curves."""
    rng = np.random.default_rng(SEED + star["tic"])
    t = lib.stitch(star["search"]).time.value
    pmax = min(pmax, (t.max() - t.min()) / 3)  # as in lib.analyse
    draws = [(0.7, pmax, True)] + ([(11.0, 40.0, False)] if pool == "B" else [])
    out = []
    for lo, hi, log in draws:
        inj, model = run.draw_injection(star, rng, lo, hi, log)
        st = dict(star)
        st["holdout"] = star["holdout"].copy()
        st["holdout"].flux = st["holdout"].flux * model(st["holdout"].time.value)
        sigs = lib.analyse(st, inject=model, p_max=pmax)
        rec = run.recovered(sigs, inj)
        one = {"inj": inj, "recovered_index": rec, "detection": False, "detection_vetting": False}
        if rec is not None:
            r = sigs[rec]
            v = vetted(st, r, thr, skip=("V9",), inject=model)
            one["detection"] = not r["detection_fails"]
            one["detection_vetting"] = one["detection"] and not v["vet"]["fails"]
            one["recovered"] = v
        one["signals"] = [run.clean(r) for r in sigs]
        out.append(one)
    return out


# ------------------------------------------------------------------- one block

def prefetch_cones(stars):
    """Gaia cones for every star of a block, before it runs (no live service during a run)."""
    pos = pd.read_csv(catalogs.path(f"tess_spoc_positions_{catalogs.DATE}.csv.gz"))
    pos = pos[pos["tic"].isin({s["tic"] for s in stars})].set_index("tic")
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda t: vet.gaia_cone(int(t), float(pos.loc[t, "ra"]),
                                            float(pos.loc[t, "dec"])), pos.index))


def sector_lists(stars):
    tic, sec = ffi.sector_table()
    want = np.array(sorted({s["tic"] for s in stars}), dtype=np.int64)
    out = {}
    for t in want:
        lo, hi = np.searchsorted(tic, [t, t + 1])
        out[int(t)] = [int(x) for x in sec[lo:hi]]
    return out


def run_stars(knd, stars, thr, out_path, procs=PROCS):
    """Run the stars in parallel, appending one line per star; stars already done are skipped."""
    done = set()
    if os.path.exists(out_path):
        for line in open(out_path):
            try:
                d = json.loads(line)
            except ValueError:
                continue
            if "error" not in d:
                done.add(d["tic"])
    todo = [s for s in stars if s["tic"] not in done]
    if knd != "inverted":
        prefetch_cones(todo)
    vet.build_context()
    with mp.Pool(procs, initializer=init, initargs=(sector_lists(todo),), maxtasksperchild=5) as p, \
            open(out_path, "a") as fh:
        for res in p.imap_unordered(job, [(knd, s, thr) for s in todo]):
            fh.write(dump(res) + "\n")
            fh.flush()
            if "error" in res:
                print("error", res["tic"], res["error"], flush=True)
    rows = [json.loads(x) for x in open(out_path)]
    last = {d["tic"]: d for d in rows}  # a retried star keeps its latest line
    print(f"{os.path.basename(out_path)}: {len(last)} stars, "
          f"{sum('error' in d for d in last.values())} errors", flush=True)


def run_block(block, change_round, procs=PROCS):
    if block.endswith("-r") and not change_round:
        raise SystemExit(f"{block} is reserved for a change round (RULES_DISCOVERY.md)")
    stars = json.load(open(BLOCKS))["blocks"][block]
    knd = kind(block)
    pools = {s["pool"] for s in stars}
    thr = None if knd == "inverted" else {p: threshold(p, OUT_DIR) for p in pools}
    os.makedirs(OUT_DIR, exist_ok=True)
    for p in sorted(pools):
        sub = [s for s in stars if s["pool"] == p]
        run_stars(knd, sub, None if thr is None else thr[p], os.path.join(OUT_DIR, f"{block}.jsonl"),
                  procs=procs)


# ------------------------------------------------------------------- scores

def load(path):
    last = {}
    for line in open(path):
        d = json.loads(line)
        last[d["tic"]] = d
    return [d for d in last.values() if "error" not in d]


def set_threshold(block, out_dir):
    """The procedure of change 12, as calibrate.py, on block IA (pool A) or IC (pool B)."""
    pool = {"IA": "A", "IC": "B"}[block.removesuffix("-r")]
    stars = load(os.path.join(out_dir, f"{block}.jsonl"))
    stat = []
    for x in stars:
        s = [lib.detection_stat(r) for r in x["signals"]]
        s = [v for v in s if v is not None]
        stat.append(max(s) if s else 0.0)
    stat.sort(reverse=True)
    allowed = len(stars) // 100
    thr = max(7.1, stat[allowed] + 1e-6) if len(stat) > allowed else 7.1
    thr = math.ceil(thr * 1e4) / 1e4
    out = {"threshold": thr, "block": block, "pool": pool, "stars": len(stars), "allowed": allowed,
           "stars_at_or_above": sum(v >= thr for v in stat),
           "top_statistics": [round(v, 2) for v in stat[:12]]}
    json.dump(out, open(os.path.join(out_dir, f"threshold_{pool}.json"), "w"), indent=1)
    return out


def check(block, out_dir):
    """Stars of block IB or ID with a signal passing D1 to D6 at the pool threshold."""
    pool = {"IB": "A", "ID": "B"}[block.removesuffix("-r")]
    thr = threshold(pool, out_dir)
    stars = load(os.path.join(out_dir, f"{block}.jsonl"))
    k = sum(any(not lib.detection_verdict(r, thr) for r in x["signals"]) for x in stars)
    out = {"block": block, "threshold": thr, "false_alarms": k, "stars": len(stars),
           "text": fmt(k, len(stars)), "mark_met": k <= 3}
    json.dump(out, open(os.path.join(out_dir, f"check_{block}.json"), "w"), indent=1)
    return out


def score_injections(block, out_dir):
    """Both scores by period and by injected SNR, with 95% intervals; D6 windows on their own
    lines."""
    rows = [i for x in load(os.path.join(out_dir, f"{block}.jsonl")) for i in x["injections"]]
    W = lib.ORBIT_P * (1 - lib.ORBIT_WIN), lib.ORBIT_P * (1 + lib.ORBIT_WIN)
    windows = [(k * W[0], k * W[1]) for k in (1, 2)]
    inside = lambda P: any(a <= P <= b for a, b in windows)  # noqa: E731
    edges = [0.7, 1, 2, 4, 8, 12.741, 14.659, 20, 25.48, 29.32, 40]
    lines = [f"# {block}: {len(rows)} injections", "",
             "Score 1: found and passing D1 to D6. Score 2: also passing every fail test except V9.",
             "Intervals are 95% Clopper-Pearson.", "",
             "| Period (d) | Score 1 | Score 2 |", "|---|---|---|"]

    def cell(sel, key):
        return fmt(sum(r[key] for r in sel), len(sel)) if sel else "none"
    for a, b in zip(edges[:-1], edges[1:]):
        sel = [r for r in rows if a <= r["inj"]["period"] < b]
        if sel:
            tag = " (D6 window)" if inside((a + b) / 2) else ""
            lines.append(f"| {a:g} to {b:g}{tag} | {cell(sel, 'detection')} | "
                         f"{cell(sel, 'detection_vetting')} |")
    lines += ["", "| Injected SNR | Score 1 | Score 2 |", "|---|---|---|"]
    for a in range(4, 20, 2):
        sel = [r for r in rows if a <= r["inj"]["snr_target"] < a + 2]
        lines.append(f"| {a} to {a + 2} | {cell(sel, 'detection')} | {cell(sel, 'detection_vetting')} |")
    out = [r for r in rows if not inside(r["inj"]["period"])]
    lines += ["", f"- Outside the D6 windows: score 1 {cell(out, 'detection')}, "
              f"score 2 {cell(out, 'detection_vetting')}"]
    for a, b in windows:
        sel = [r for r in rows if a <= r["inj"]["period"] <= b]
        lines.append(f"- D6 window {a:.2f} to {b:.2f} d: score 1 {cell(sel, 'detection')}, "
                     f"score 2 {cell(sel, 'detection_vetting')}")
    text = "\n".join(lines) + "\n"
    open(os.path.join(out_dir, f"{block}_report.md"), "w").write(text)
    return text


def score_eb(block, out_dir):
    """Stars with a signal meeting points 1, 2, 3 and 5 of "Candidate" (V1 was left out when the
    block ran). Mark: at most 5%. Each pool is also given alone."""
    stars = load(os.path.join(out_dir, f"{block}.jsonl"))
    hit = {x["tic"]: any(s.get("vet", {}).get("auto_candidate") for s in x["signals"]) for x in stars}
    out = {"block": block, "candidates": sum(hit.values()), "stars": len(stars),
           "text": fmt(sum(hit.values()), len(stars)),
           "mark_met": sum(hit.values()) <= 0.05 * len(stars)}
    for p in ("A", "B"):
        sel = [x["tic"] for x in stars if x["pool"] == p]
        out[f"pool {p}"] = fmt(sum(hit[t] for t in sel), len(sel)) if sel else "none"
    json.dump(out, open(os.path.join(out_dir, f"score_{block}.json"), "w"), indent=1)
    return out


def score_k(block, out_dir):
    """Known planets with an expected SNR of 10 or more, recovered when the signal at the
    catalogue period passes D1 to D6 and every fail test. Mark: 90%."""
    stars = load(os.path.join(out_dir, f"{block}.jsonl"))
    rows = []
    for x in stars:
        if x["expected_snr"] < 10:
            continue
        s = x["signals"][x["match"]] if x["match"] is not None else None
        ok = bool(s and "vet" in s and not s["vet"]["fails"])
        why = ("recovered" if ok else "not found at the catalogue period" if s is None else
               "; ".join(s["signal"]["detection_fails"]) if "vet" not in s else
               "; ".join(s["vet"]["fails"]))
        rows.append({"tic": x["tic"], "expected_snr": round(x["expected_snr"], 1), "ok": ok,
                     "why": why})
    k = sum(r["ok"] for r in rows)
    out = {"block": block, "recovered": k, "planets": len(rows),
           "below_expected_snr_10": len(stars) - len(rows),
           "text": fmt(k, len(rows)) if rows else "none", "mark_met": bool(rows) and k >= 0.9 * len(rows),
           "not_recovered": [r for r in rows if not r["ok"]]}
    json.dump(out, open(os.path.join(out_dir, f"score_{block}.json"), "w"), indent=1)
    return out


# ------------------------------------------------------------------- pilot crash test

def pilot():
    """Every kind of job and every score on pilot stars only. No block star is run. Writes only
    whether each step ran; the pilot signals are not looked at."""
    rows = [json.loads(x) for x in open(os.path.join(ROOT, "results", "pilot_ffi.jsonl"))]
    stars = [{"tic": r["tic"], "pool": r["pool"], "run": r["run"], "hold": r["hold"]}
             for r in rows if r.get("stage") == "pilot"]
    in_blocks = {s["tic"] for v in json.load(open(BLOCKS))["blocks"].values() for s in v}
    assert not in_blocks & {s["tic"] for s in stars}, "a pilot star is in a block"
    A = [s for s in stars if s["pool"] == "A"]
    B = [s for s in stars if s["pool"] == "B"]
    os.makedirs(PILOT_DIR, exist_ok=True)
    for f in os.listdir(PILOT_DIR):
        os.remove(os.path.join(PILOT_DIR, f))
    fake_k = [{**A[5], "cat_period": 3.0, "cat_epoch_btjd": 3000.0, "cat_duration_h": 3.0}]
    plan = [("inverted", "IA", A[:2]), ("inverted", "IC", B[:2]),
            ("injection", "INJ-A", A[2:4]), ("injection", "INJ-B", B[2:3]),
            ("eb", "EB", [A[4], B[3]]), ("known", "K-A", fake_k), ("search", "SEARCH-A", A[6:7])]
    report = {}
    for knd, name, sub in plan:
        t = time.time()
        run_stars(knd, sub, 7.1, os.path.join(PILOT_DIR, f"{name}.jsonl"), procs=min(PROCS, 4))
        rows = [json.loads(x) for x in open(os.path.join(PILOT_DIR, f"{name}.jsonl"))]
        report[name] = {"kind": knd, "stars": len(rows), "errors": [r["error"] for r in rows if "error" in r],
                        "wall_s": round(time.time() - t)}
    # scores, on pilot outputs: threshold from the pilot IA and IC files, check on the same files
    for blk in ("IA", "IC"):
        try:
            set_threshold(blk, PILOT_DIR)
            report[f"threshold {blk}"] = "ran"
        except Exception as e:
            report[f"threshold {blk}"] = "error: " + repr(e)
    for src, blk in (("IA", "IB"), ("IC", "ID")):
        os.replace(os.path.join(PILOT_DIR, f"{src}.jsonl"), os.path.join(PILOT_DIR, f"{blk}.jsonl"))
        try:
            check(blk, PILOT_DIR)
            report[f"check {blk}"] = "ran"
        except Exception as e:
            report[f"check {blk}"] = "error: " + repr(e)
    for blk in ("INJ-A", "INJ-B"):
        try:
            score_injections(blk, PILOT_DIR)
            report[f"score {blk}"] = "ran"
        except Exception as e:
            report[f"score {blk}"] = "error: " + repr(e)
    json.dump(report, open(os.path.join(PILOT_DIR, "crash_test.json"), "w"), indent=1)
    print(json.dumps(report, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "threshold", "check", "score-inj", "score-eb", "score-k",
                                    "pilot"])
    ap.add_argument("block", nargs="?")
    ap.add_argument("--confirm")
    ap.add_argument("--change-round", action="store_true")
    ap.add_argument("--procs", type=int, default=PROCS)
    a = ap.parse_args()
    global OUT_DIR
    if a.change_round:
        OUT_DIR = ROUND_DIR
    if a.cmd == "pilot":
        return pilot()
    if a.block is None:
        raise SystemExit("name a block")
    if a.cmd == "run":
        if a.confirm != a.block:
            raise SystemExit(f"to run block {a.block}, add --confirm {a.block}")
        return run_block(a.block, a.change_round, a.procs)
    if a.block.endswith("-r") and not a.change_round:
        raise SystemExit(f"{a.block} is reserved for a change round")
    f = {"threshold": set_threshold, "check": check, "score-inj": score_injections,
         "score-eb": score_eb, "score-k": score_k}[a.cmd]
    print(f(a.block, OUT_DIR))


if __name__ == "__main__":
    main()
