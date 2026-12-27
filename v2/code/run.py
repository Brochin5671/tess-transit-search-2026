"""Run one block of v2 (RULES_V2.md, "Blocks", "Order and freeze").

Each star writes one JSON line with fsync. A restart skips stars already written without an
error, and errors run again in a second pass. About once a minute the run writes one progress
line to its log.
"""
import os

# One thread per worker for the numerical libraries, set before numpy loads
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import collections
import hashlib
import json
import sys
import threading
import time
import traceback
from contextlib import contextmanager
from multiprocessing import get_context

import numpy as np
from scipy import optimize

import lc as L
import net
import search
from lc import v1

ROOT = L.ROOT
RULES = os.path.join(ROOT, "v2", "RULES_V2.md")
SEED = 20261219
STAR_WALL_S = 1800  # per-star wall limit
KINDS = ("inverted", "injection", "known", "eb", "search")
SKIP = {"eb": ("V1", "KO"), "known": ("KO",), "injection": ("KO",), "search": ()}
TR_KINDS = ("search", "known")  # TRICERATOPS in SEARCH and K only
BLOCK_KIND = {"IA": "inverted", "IB": "inverted", "I-r": "inverted", "INJ": "injection",
              "INJ-r": "injection", "K": "known", "K-r": "known", "EB": "eb", "EB-r": "eb",
              "SEARCH": "search", "SEARCH-TAIL": "search"}  # RULES_V2.md lines 36 to 43
SEARCH_BATCH = 1000  # SEARCH runs in batches of 1,000 in rank order (RULES_V2.md line 318)
TR_SEEDS = [SEED + k for k in range(5)]  # a candidate's TR runs once per seed
K_TR_SAMPLE = 30  # in K, TR runs on a fixed sample of planets only
TR_DIR = os.environ.get("V2_TR_DIR") or os.path.join(ROOT, "data", "v2_tr_inputs")


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def code_hash():
    h = hashlib.sha256()
    here = os.path.dirname(os.path.abspath(__file__))
    for fn in sorted(os.listdir(here)) + ["ext/leo_run.py", "ext/tr_run.py"]:
        p = os.path.join(here, fn)
        if fn.endswith(".py") and os.path.isfile(p):
            h.update(open(p, "rb").read())
    return h.hexdigest()


def dump(d):
    return json.dumps(d, default=lambda o: o.item() if hasattr(o, "item") else str(o))


def public(r):
    """A signal's numbers without the arrays and light curves kept for vetting."""
    return {k: v for k, v in r.items() if not k.startswith("_")}


# ------------------------------------------------------------------- injections

def tls_max_duration(P, star):
    """A duration that TLS surely searches at period P (days), so a draw never asks for more.
    TLS caps the width at T14 of a 2 Jupiter radius planet around R_star_max with the mass it pairs
    with it, at most 0.12 P (transitleastsquares 2.3.0, grid.duration_limit_masses, core.py line
    160), widened by 1 + P/span (core.py lines 165 to 171), which only lets it search longer. Its
    trial widths step by DURATION_GRID_STEP (1.1), so the longest one tried can lie up to that
    factor below the cap. The cap divided by the step is therefore always searched."""
    from transitleastsquares import grid, tls_constants as C
    kw = search.tls_kwargs(star)
    rmin, rmax = kw.get("R_star_min", C.R_STAR_MIN), kw.get("R_star_max", C.R_STAR_MAX)
    mmin, mmax = kw.get("M_star_min", C.M_STAR_MIN), kw.get("M_star_max", C.M_STAR_MAX)
    _, m_long = grid.duration_limit_masses(rmin, rmax, mmin, mmax)
    cap = float(grid.T14(rmax, m_long, P, C.FRACTIONAL_TRANSIT_DURATION_MAX, False)) * P
    return cap / C.DURATION_GRID_STEP


def draw_injection(star, rng, pmax):
    """One transit: period log-uniform from 0.5 d to the longest period searched, injected SNR
    uniform 4 to 20, impact parameter uniform 0 to 0.9, duration from TIC density (v1 formula),
    with at least 3 full transits if 100 tries allow. Model: v1 trapezoid.
    RULES_V2.md change 5: only draws inside the search grid count. A draw whose duration is
    longer than TLS searches at its period is drawn again; `grid_redraws` counts them.
    Change 16: `snr_target` is the box-mean SNR; `snr_flat` is the flat-bottom SNR of before."""
    raw, flat = L.prepare(star)
    t = np.asarray(raw.time.value, float)
    sw = float(np.nanstd(v1.vals(flat.flux)))
    cad = np.median(np.diff(t))
    rho = v1.tic_density(star["meta"])
    rho = rho if rho is not None and np.isfinite(rho) and rho > 0 else 1.41  # v1 default, also for NaN
    redraws = 0
    for _ in range(100):
        P = float(np.exp(rng.uniform(np.log(L.P_MIN), np.log(pmax))))
        t0 = float(t.min() + rng.uniform(0, P))
        b = float(rng.uniform(0, 0.9))
        t14 = 13 / 24 * (P / 365.25) ** (1 / 3) * (1.41 / rho) ** (1 / 3) * np.sqrt(1 - b ** 2)
        inside = t14 <= tls_max_duration(P, star)
        if not inside:
            redraws += 1
            continue
        _, _, n = v1.box_depths(t, np.ones_like(t), P, t0, t14)
        if (n >= 0.5 * t14 / cad).sum() >= 3:
            break
    if not inside:
        _, _, n = v1.box_depths(t, np.ones_like(t), P, t0, t14)
    n_in = n[n >= 0.5 * t14 / cad].sum()
    snr = float(rng.uniform(4, 20))
    # RULES_V2.md change 16: the injected SNR is that of the box-mean depth, the depth a box
    # measures and the threshold applies to. The trapezoid's mean depth over T14 is depth x
    # (1 - frac), with frac from the depth itself, so the flat-bottom depth is solved for.
    box = snr * sw / np.sqrt(max(n_in, 1))
    frac_of = lambda d: float(np.clip(np.sqrt(d) / (1 - b ** 2), 0.02, 0.45))  # noqa: E731
    depth = optimize.brentq(lambda d: d * (1 - frac_of(d)) - box, box, box / (1 - 0.45) * (1 + 1e-9),
                            xtol=1e-14) if np.isfinite(box) and box > 0 else box
    frac = frac_of(depth)

    def model(tt):
        return v1.trapezoid(v1.phase_time(np.asarray(tt, float), P, t0), 0.0, depth, t14, frac)
    return {"period": P, "t0": t0, "t14": t14, "depth": depth, "b": b, "snr_target": snr,
            "depth_box": depth * (1 - frac), "frac": frac, "snr_flat": float(depth * np.sqrt(max(n_in, 1)) / sw),
            "full_transits": int((n >= 0.5 * t14 / cad).sum()), "inside_grid": bool(inside),
            "grid_redraws": redraws, "tls_max_duration": tls_max_duration(P, star)}, model


def recovered(sigs, inj):
    """v1: the first signal at the injected period (within 1%) and phase."""
    for i, r in enumerate(sigs):
        if v1.period_match(r["period"], inj["period"], tol=0.01, factors=(1,)) and \
                abs(v1.phase_time(r["t0"], inj["period"], inj["t0"])) < inj["t14"]:
            return i
    return None


# ------------------------------------------------------------------- one star

RUN = {}  # set in the parent before the workers fork: kind, threshold, run context


def prepare_run(run):
    """Build the run context once, in the parent. A missing file stops the run here, with an
    error, never inside a worker (a failing pool initializer restarts without end)."""
    global RUN
    RUN = dict(run)
    if run.get("need_vet"):
        import vetting
        plain = ("nemesis_date", "cats_date")
        files = {k: (v if k in plain or os.path.isabs(v) else os.path.join(ROOT, v))
                 for k, v in run["ctx_files"].items()}
        for k, v in files.items():
            if k not in plain and not os.path.exists(v):
                raise SystemExit(f"run context file missing: {v}")
        RUN["ctx"] = vetting.run_context(**files)
        if "KO" not in SKIP[run["kind"]]:  # one SIMBAD outage check per run
            flag = run.get("simbad_flag")
            if flag and os.path.exists(flag):
                os.remove(flag)
            RUN["simbad_check"] = vetting.simbad_check(flag)
            RUN["ctx"]["simbad_flag"] = flag


def outcome(v, sig, thr_fails):
    """Outcome before the written review (RULES_V2.md, "Outcomes")."""
    import vetting
    if thr_fails:
        return "Rejected"
    s = vetting.summary(v)
    if "KO" in s["fails"]:
        return "Known"
    if s["fails"]:
        return "Rejected"
    if s["unavailable"]:
        return "Unavailable"
    return "Flagged"  # stays Flagged until TR has run and the C4 review and C6 are written


def k_tr_sample(stars):
    """The K planets that get TR: K_TR_SAMPLE drawn with the block seed from the block list,
    before the block runs. The same list gives the same sample on a restart."""
    keys = sorted((int(s["tic"]), float(s["cat_period"])) for s in stars)
    pick = np.random.default_rng(SEED).choice(len(keys), min(K_TR_SAMPLE, len(keys)), replace=False)
    return sorted(keys[i] for i in pick)


def vet_signal(star, sig, kind, inject=None, holdout=None, tr=True):
    import ext
    import vetting
    out = {"signal": public(sig)}
    out["leo"] = net.tested(ext.leo, star, sig)
    if kind == "inverted":
        return out
    v = vetting.vet(star, sig, RUN["ctx"], skip=SKIP[kind], inject=inject, holdout=holdout)
    out["tests"] = v
    out["summary"] = vetting.summary(v)
    out["outcome"] = outcome(v, sig, sig["detection_fails"])
    if kind in TR_KINDS and not tr:
        out["tr"] = {"result": "not run", "detail": "not the signal of a planet in the K TR sample"}
    elif kind in TR_KINDS and tr_ready(out, pending_ok=True):
        p = os.path.join(TR_DIR, RUN["block"], f"{star['tic']}_{sig['period']:.6f}.json")
        os.makedirs(os.path.dirname(p), exist_ok=True)
        inp = ext.tr_input(star, sig)
        if kind == "search":  # reaches the C4 review: 5 seeds, the median FPP
            inp["seeds"] = TR_SEEDS
        json.dump(inp, open(p, "w"))
        out["tr"] = {"result": "PENDING", "input": os.path.relpath(p, ROOT)}
    return out


def catalogue_snr(star, entry, pmax, thr):
    """K: the planet's best SNR in the data it has. The catalogue ephemeris (TOI list) is fitted
    and measured with the planet's own transits masked from L2 and L3, as for a found signal, so
    the calibration can tell a planet below the threshold from a missed one (RULES_V2.md change 3)."""
    toi = RUN["ctx"]["lists"]["TOI"]
    m = toi[(toi["tic"] == int(entry["tic"])) & ((toi["period"] / entry["cat_period"] - 1).abs() < 0.01)]
    if m.empty or not np.isfinite(m["epoch"].iloc[0]) or not np.isfinite(m["duration_h"].iloc[0]):
        return {"result": "no ephemeris", "detail": "no TOI row with an epoch and a duration"}
    r = m.iloc[0]
    try:
        res, _, _ = search.fit_and_measure(dict(star), float(entry["cat_period"]), float(r["epoch"]) - 2457000.0,
                                           float(r["duration_h"]) / 24, lambda t: np.zeros(len(t), bool), pmax)
    except net.StarTimeout:
        raise
    except Exception as e:  # a measurement failure must not lose the star's record
        return {"result": "error", "detail": repr(e)[:300]}
    return {"result": "info", "toi": str(r["name"]), "period": res["period"], "snr_red": res["snr_red"],
            "snr_null": res["snr_null"], "n_transits": res["n_transits"], "depth": res["depth"],
            "detection_fails": search.detection_fails(res, thr)}


def tr_ready(v, pending_ok=False):
    """C1 to C3 and C5 hold (C5 only where KO runs). RV and NSS may still be PENDING in the
    worker; the block batch step decides with their results."""
    s = v["summary"]
    un = [x for x in s["unavailable"] if not (pending_ok and v["tests"][x]["result"] == "PENDING")]
    return not v["signal"]["detection_fails"] and not s["fails"] and not un


def net_waits(w0):
    """Network seconds per service since `w0` in this process (net.WAIT), cache hits not counted.
    v1's own calls (V9 and V10) are not in it."""
    return {k: round(v - w0.get(k, 0.0), 1) for k, v in net.WAIT.items() if v - w0.get(k, 0.0) > 0.05}


def job(entry):
    kind, s = RUN["kind"], entry
    base = {"tic": s["tic"], "run": s["run"], "hold": s["hold"]}
    if "cat_period" in s:  # K: one record per planet (rec_key)
        base["cat_period"] = s["cat_period"]
    t_start = time.time()
    w0 = dict(net.WAIT)  # this worker's network seconds so far
    try:
        with net.wall_limit(STAR_WALL_S, net.StarTimeout):
            star = L.load_star(s["tic"], s["run"], s["hold"])
            thr = RUN["threshold"]
            if kind == "injection":
                rng = np.random.default_rng(SEED + s["tic"])
                pmax = L.p_max(np.concatenate([np.asarray(x.time.value) for x in star["search"]]))
                res_inj = []
                for k in range(2):  # 2 injections per star, separate runs
                    inj, model = draw_injection(star, rng, pmax)
                    h = star["holdout"].copy()
                    h.flux = h.flux * model(h.time.value)
                    sigs, st = search.analyse(star, thr, inject=model)
                    st = dict(st, holdout=h)
                    rec = recovered(sigs, inj)
                    one = {"inj": inj, "recovered_index": rec, "score1": False, "score2": False,
                           "l3": st["l3"],
                           # recorded and not vetted (RULES_V2.md, "Changes", 2026-12-19)
                           "other_signals": [public(x) for j, x in enumerate(sigs) if j != rec]}
                    if rec is not None:
                        r = sigs[rec]
                        one["score1"] = not r["detection_fails"]
                        if one["score1"]:
                            v = vet_signal(st, r, "injection", inject=model, holdout=h)
                            s_ = v["summary"]
                            one["score2"] = not [x for x in s_["fails"] if x not in ("V9", "KO")] and \
                                not [x for x in s_["unavailable"] if x not in ("V9", "KO")]
                            one["vet"] = v
                        else:
                            one["signal"] = public(r)
                    res_inj.append(one)
                return {**base, "injections": res_inj, "wall_s": round(time.time() - t_start, 1),
                        "net_wait_s": net_waits(w0)}
            tf = (lambda f: 2 - f) if kind == "inverted" else None
            sigs, st = search.analyse(star, thr, flux_transform=tf)
            match = None
            if kind == "known":
                match = next((i for i, r in enumerate(sigs) if v1.period_match(
                    r["period"], s["cat_period"], tol=0.01, factors=(1,))), None)
                sampled = [int(s["tic"]), float(s["cat_period"])] in RUN["tr_sample"]
            out = []
            for i, r in enumerate(sigs):
                if r["detection_fails"]:
                    out.append({"signal": public(r)})
                else:
                    tr = kind != "known" or (sampled and i == match)
                    out.append(vet_signal(st, r, kind, tr=tr))
            rec = {**base, "signals": out, "l3": st["l3"]}
            if kind == "known":
                rec["match"] = match
                pmax = L.p_max(np.concatenate([np.asarray(x.time.value) for x in st["search"]]))
                rec["catalogue_snr"] = catalogue_snr(st, s, pmax, thr)
            rec.update(wall_s=round(time.time() - t_start, 1), net_wait_s=net_waits(w0))
            return rec
    except Exception as e:
        kind_err = "timeout" if isinstance(e, net.StarTimeout) else "error"
        return {**base, kind_err: repr(e)[:500], "trace": traceback.format_exc()[-1500:],
                "wall_s": round(time.time() - t_start, 1),
                "net_wait_s": net_waits(w0)}


# ------------------------------------------------------------------- progress

class Progress:
    """One plain log line about once a minute."""

    def __init__(self, step, batch, n_batches, total, step_left_after, log):
        self.step, self.batch, self.n_batches = step, batch, n_batches
        self.total, self.after, self.log = total, step_left_after, log
        self.done = self.errors = self.unavail = 0
        self.t0 = time.time()
        self.finished = collections.deque(maxlen=51)
        self.lock = threading.Lock()
        self.stop = threading.Event()
        threading.Thread(target=self._timer, daemon=True).start()

    def add(self, rec):
        with self.lock:
            self.done += 1
            self.finished.append(time.time())
            if "error" in rec or "timeout" in rec:
                self.errors += 1
            self.unavail += json.dumps(rec, default=str).count('"UNAVAILABLE"')

    @staticmethod
    def hms(s):
        if s is None or not np.isfinite(s):
            return "?"
        s = int(s)
        return f"{s // 3600}:{(s % 3600) // 60:02d}"

    def line(self):
        with self.lock:
            el = time.time() - self.t0
            gap = (np.diff(self.finished).mean() if len(self.finished) >= 2 else
                   el / self.done if self.done else None)
            left = self.total - self.done
            eta_b = gap * left if gap else None
            eta_s = gap * (left + self.after) if gap else None
            pct = 100 * self.done / self.total if self.total else 100.0
            return (f"{time.strftime('%Y-%m-%d %H:%M:%S')} | step {self.step} | batch "
                    f"{self.batch}/{self.n_batches} | {self.done}/{self.total} stars ({pct:.1f}%) | "
                    f"elapsed {self.hms(el)} | ETA batch {self.hms(eta_b)}, step {self.hms(eta_s)} | "
                    f"errors {self.errors} | UNAVAILABLE {self.unavail}")

    def _timer(self):
        while not self.stop.wait(60):
            print(self.line(), file=self.log, flush=True)

    def close(self):
        self.stop.set()
        print(self.line(), file=self.log, flush=True)


# ------------------------------------------------------------------- run lock

class RunLocked(SystemExit):
    pass


def _alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


@contextmanager
def run_lock(folder):
    """One runner at a time in a run folder: a lock file with the PID, created atomically. A lock
    whose PID is dead is removed. The same process may take its own lock again (nesting)."""
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, ".run.lock")
    me = os.getpid()
    owned = False
    while not owned:
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, str(me).encode())
            os.close(fd)
            owned = True
        except FileExistsError:
            try:
                pid = int(open(path).read().strip() or 0)
            except (OSError, ValueError):
                pid = 0
            if pid == me:
                yield  # already held by this process
                return
            if pid and _alive(pid):
                raise RunLocked(f"run folder {folder} is locked by live process {pid}")
            os.remove(path)  # stale lock of a dead process
    try:
        yield
    finally:
        try:
            if int(open(path).read().strip()) == me:
                os.remove(path)
        except (OSError, ValueError):
            pass


# ------------------------------------------------------------------- block

def rec_key(d):
    """The key of a star entry or record: the TIC, plus the catalogue period in K, where one star
    can hold two planets."""
    return (int(d["tic"]), d.get("cat_period"))


def done_keys(path):
    if not os.path.exists(path):
        return set()
    out = set()
    for ln in open(path):
        try:
            d = json.loads(ln)
        except json.JSONDecodeError:
            continue
        if "tic" in d and "error" not in d and "timeout" not in d:
            out.add(rec_key(d))
    return out


PROCS = 12  # 12 processes, at most 4 long stars at once, workers recycled
MAX_TASKS_PER_CHILD = 8  # a worker's private memory grows about 31 MB a star; a new one starts after 8
LONG_RUN = 6  # a star with a search run of this many sectors or more is a long star
MAX_LONG = 4  # long stars running at once


def is_long(s):
    return len(s["run"]) >= LONG_RUN


def imap_capped(pool, fn, items, procs, max_long=MAX_LONG):
    """`pool.imap_unordered(fn, items)` with chunksize 1, in hand-out order, but with at most
    `procs` items in the pool and at most `max_long` long ones (`is_long`) among them. A long item
    waits while that many run, and the items after it go ahead; waiting long items go first when a
    place frees. A worker's error is raised here, as imap_unordered raises it."""
    import queue
    q = queue.Queue()
    todo, held = collections.deque(items), collections.deque()
    running = n_long = 0

    def submit(x):
        lg = is_long(x)
        pool.apply_async(fn, (x,), callback=lambda r: q.put((lg, r, None)),
                         error_callback=lambda e: q.put((lg, None, e)))
        return lg

    def fill():
        nonlocal running, n_long
        while running < procs:
            if held and n_long < max_long:
                x = held.popleft()
            elif todo:
                x = todo.popleft()
                if is_long(x) and n_long >= max_long:
                    held.append(x)
                    continue
            else:
                break
            n_long += submit(x)
            running += 1
    fill()
    while running:
        lg, r, e = q.get()
        running -= 1
        n_long -= lg
        if e is not None:
            raise e
        fill()
        yield r


def run_block(name, kind, stars, threshold, out_path, procs, ctx_files=None, batch=1,
              n_batches=1, step_left_after=0, log=sys.stdout, stars_file=None):
    with run_lock(os.path.dirname(out_path)):
        _run_block(name, kind, stars, threshold, out_path, procs, ctx_files, batch, n_batches,
                   step_left_after, log, stars_file)


def _run_block(name, kind, stars, threshold, out_path, procs, ctx_files, batch, n_batches,
               step_left_after, log, stars_file=None):
    import ext
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    removed, kept = ext.sweep_tmp()  # folders of runners that were killed
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | {name} | temp sweep: removed {removed} folders "
          f"of dead runners, kept {kept} of live ones", file=log, flush=True)
    tr_sample = [list(k) for k in k_tr_sample(stars)] if kind == "known" else None
    run = {"kind": kind, "threshold": threshold, "need_vet": kind != "inverted",
           "ctx_files": ctx_files, "block": name, "tr_sample": tr_sample,
           "simbad_flag": out_path + ".simbad_down"}
    prepare_run(run)
    if "simbad_check" in RUN:
        print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | {name} | SIMBAD check: {dump(RUN['simbad_check'])}",
              file=log, flush=True)
    if not os.path.exists(out_path):
        with open(out_path, "w") as fh:
            fh.write(dump({"header": True, "block": name, "kind": kind, "code_sha256": code_hash(),
                           "rules_sha256": sha(RULES), "threshold": threshold, "tr_sample": tr_sample,
                           "stars_file": stars_file, "batch": batch, "n_batches": n_batches,
                           "simbad_check": RUN.get("simbad_check"),
                           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}) + "\n")
    for _ in (1, 2):  # second pass runs the errors again
        done = done_keys(out_path)
        todo = [s for s in stars if rec_key(s) not in done]
        if not todo:
            break
        prog = Progress(name, batch, n_batches, len(todo), step_left_after, log)
        with get_context("fork").Pool(procs, maxtasksperchild=MAX_TASKS_PER_CHILD) as pool, \
                open(out_path, "a") as fh:
            for rec in imap_capped(pool, job, todo, procs):
                fh.write(dump(rec) + "\n")
                fh.flush()
                os.fsync(fh.fileno())
                prog.add(rec)
        prog.close()


# ------------------------------------------------------------------- block batch step

def vetted_items(rec):
    """(holder dict, vet dict) of every vetted signal in a record."""
    out = []
    for s_ in rec.get("signals", []):
        if "tests" in s_:
            out.append((s_, s_))
    for inj in rec.get("injections", []):
        if "vet" in inj and "tests" in inj["vet"]:
            out.append((inj, inj["vet"]))
    return out


TR_BANDS_SOURCE = "Giacalone et al. 2021, AJ 161, 24, Section IV.1"
TR_LOW_SNR = 15  # same paper: "FPP alone does not appear to be a reliable predictor of TOI
#                  disposition when SNR<15"


def tr_band(fpp, nfpp):
    """The paper's band of an FPP and NFPP, as information only (RULES_V2.md sets no threshold).
    The paper validates with 2-minute data only, and these 200-s FFIs were not tested, so the band
    never uses the word "validated"."""
    if nfpp > 0.1:
        return "NFPP above 0.1"
    if fpp < 0.015 and nfpp < 1e-3:
        return "FPP below 0.015 and NFPP below 1e-3"
    if fpp < 0.5 and nfpp < 1e-3:
        return "FPP below 0.5 and NFPP below 1e-3"
    return "none of the paper's bands"


def tr_band_counts(seeds):
    """How many of a candidate's TR seeds fall in each band."""
    c = {}
    for x in seeds:
        b = tr_band(x["FPP"], x["NFPP"])
        c[b] = c.get(b, 0) + 1
    return c


def tr_reading(fpp, nfpp, sig):
    """The fields the sheet shows next to a TR result: the band and the low-SNR flag."""
    snr = sig.get("snr_red")
    return {"band": tr_band(fpp, nfpp), "band_source": TR_BANDS_SOURCE, "snr_red": snr,
            "detection_stat": sig.get("detection_stat"),
            "snr_under_15": snr is None or snr < TR_LOW_SNR}


def last_records(lines):
    """The last record of each entry, by rec_key. An error runs again, and its new record counts."""
    last = {}
    for d in lines:
        if not d.get("header"):
            last[rec_key(d)] = d
    return last


def put_rv_nss(t, k, new):
    """Set RV or NSS from the batch step. A failed query never replaces a result the test already
    has, and a result that replaces an UNAVAILABLE keeps it in `attempts`.
    A new result keeps the old result's `attempts`, so a batch rerun loses none."""
    old = t.get(k)
    if old is not None and old.get("result") not in ("PENDING", net.UNAVAILABLE) \
            and new.get("result") == net.UNAVAILABLE:
        return
    if old is not None:
        prior = list(old.get("attempts", []))
        if old.get("result") == net.UNAVAILABLE:
            prior.append({x: y for x, y in old.items() if x != "attempts"})
        if prior:
            new = dict(new, attempts=prior)
    t[k] = new


def post_block(out_path, kind, log=sys.stdout):
    """Fill RV and NSS for every vetted signal of the block in a few batch queries, work the
    outcomes out again, then run TRICERATOPS where C1 to C3 and C5 hold. Rewrites the file."""
    import ext
    import vetting
    lines = [json.loads(x) for x in open(out_path)]
    header = [d for d in lines if d.get("header")]
    last = last_records(lines)
    items = [(rec, h, v) for rec in last.values() for h, v in vetted_items(rec)]
    if not items:
        return
    t0 = time.time()
    targets = {}
    for rec, h, v in items:
        c = v["tests"].get("context", {})
        if c.get("dr3") is not None:
            targets[rec["tic"]] = (int(c["dr3"]), c["ra"], c["dec"], c["pmra"], c["pmdec"])
    try:
        dr4 = vetting.batch_dr4_ids(targets)
        ids = [x[0] for x in dr4.values()]
        nss_rows = vetting.batch_nss(ids)
        rv_data = vetting.batch_rv(ids)
        ok = True
    except net.Unavailable as e:
        ok, err = False, str(e)[:300]
    rv_rows = getattr(rv_data, "rows", None) if ok else None
    lost_rv = []
    for rec, h, v in items:
        t = v["tests"]
        sig = v["signal"]
        ctx_ok = t.get("context", {}).get("result") == "info"
        if not ok or not ctx_ok:  # a failed batch query, or no Gaia context for this signal
            why = err if not ok else "no Gaia context: " + str(t.get("context", {}).get("detail", "missing"))
            for k in ("RV", "NSS"):
                if k in t:
                    put_rv_nss(t, k, {"result": net.UNAVAILABLE, "detail": why, "cause_class": net.RETRYABLE,
                                      "cause": "Gaia batch query" if not ok else "Gaia context"})
        else:
            d4 = dr4.get(rec["tic"], (None, "no Gaia DR3 match"))
            t["context"]["dr4"], t["context"]["dr4_match"] = d4
            if d4[0] is None:
                put_rv_nss(t, "RV", {"result": net.NO_DATA, "detail": d4[1]})
                put_rv_nss(t, "NSS", {"result": net.NO_DATA, "detail": d4[1]})
            else:
                put_rv_nss(t, "RV", vetting.rv_compute(rv_data.get(d4[0]), sig, t["context"].get("mass"),
                                                      ruwe=t.get("V3", {}).get("ruwe")))
                put_rv_nss(t, "NSS", vetting.nss_from(nss_rows.get(d4[0], []), sig))
            if rv_rows is not None:  # a star with DR4 epochs must never get RV NO DATA
                t["context"]["dr4_rv_rows"] = rv_rows.get(d4[0], 0) if d4[0] is not None else 0
                if t["context"]["dr4_rv_rows"] and t["RV"].get("result") == net.NO_DATA:
                    lost_rv.append(f"TIC {rec['tic']} P {sig['period']:.4f}: {t['context']['dr4_rv_rows']} "
                                   f"epoch rows, RV NO DATA ({t['RV'].get('detail')})")
        v["summary"] = vetting.summary({k: x for k, x in t.items() if k != "context"})
        v["outcome"] = outcome({k: x for k, x in t.items() if k != "context"}, sig, sig["detection_fails"])
        if "score2" in h:  # injection Score 2: every fail test except V9 and KO
            s_ = v["summary"]
            h["score2"] = h["score1"] and not [x for x in s_["fails"] + s_["unavailable"]
                                              if x not in ("V9", "KO")]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | batch step | {len(items)} vetted signals | "
          f"RV, NSS and DR4 IDs in {time.time() - t0:.0f} s", file=log, flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | batch step | RV check | "
          + ("not run, the batch query failed" if rv_rows is None else
             f"{len(lost_rv)} signals with DR4 epochs got RV NO DATA") + "".join("\n    " + b for b in lost_rv),
          file=log, flush=True)
    t1, n_tr = time.time(), 0
    pending = [(rec, h, v) for rec, h, v in items if (v.get("tr") or {}).get("result") == "PENDING"]
    prog = Progress(f"{os.path.basename(out_path)} TRICERATOPS", 1, 1, len(pending), 0, log) \
        if pending else None  # the batch step writes its progress line too
    for rec, h, v in pending:
        tr = v["tr"]
        if tr_ready(v):
            inp = json.load(open(os.path.join(ROOT, tr["input"])))
            t_tr = time.time()
            v["tr"] = net.tested(ext.tr_run, inp)
            v["tr"]["wall_s"] = round(time.time() - t_tr, 1)
            if "FPP" in v["tr"]:
                v["tr"].update(tr_reading(v["tr"]["FPP"], v["tr"]["NFPP"], v["signal"]))
                if v["tr"].get("seeds"):
                    v["tr"]["band_counts"] = tr_band_counts(v["tr"]["seeds"])
            n_tr += 1
        else:
            v["tr"] = {"result": "not run", "detail": "C1 to C3 or C5 no longer hold"}
        if tr.get("attempts"):  # a retried TR keeps its earlier results
            v["tr"]["attempts"] = tr["attempts"]
        prog.add({"tr": v["tr"]})
    if prog:
        prog.close()
    if n_tr:
        print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | batch step | TRICERATOPS on {n_tr} signals "
              f"in {time.time() - t1:.0f} s", file=log, flush=True)
    tmp = out_path + ".tmp"
    with open(tmp, "w") as fh:
        for d in header + list(last.values()):
            fh.write(dump(d) + "\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, out_path)


def search_batch(stars, k):
    """Batch k (from 1) of a ranked SEARCH list: stars (k - 1) x 1,000 to k x 1,000 in rank order."""
    n = -(-len(stars) // SEARCH_BATCH)
    if k is None or not 1 <= k <= n:
        raise SystemExit(f"SEARCH runs in batches of {SEARCH_BATCH}: give --batch from 1 to {n}")
    return stars[(k - 1) * SEARCH_BATCH:k * SEARCH_BATCH], k, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("block")
    ap.add_argument("kind", choices=KINDS)
    ap.add_argument("stars", help="JSON list of {tic, run, hold, ...}, or the blocks file")
    ap.add_argument("--threshold", type=float, default=search.SNR_START)
    ap.add_argument("--out", required=True)
    ap.add_argument("--procs", type=int, default=PROCS)
    ap.add_argument("--ctx", required=True, help="JSON with toi_csv, ctoi_csv, nasa_csv, nemesis_date")
    ap.add_argument("--batch", type=int, help="SEARCH and SEARCH-TAIL: the batch of 1,000 to run, from 1")
    a = ap.parse_args()
    stars = json.load(open(a.stars))
    if isinstance(stars, dict):  # the blocks file (code/blocks.py): take the named block
        if BLOCK_KIND.get(a.block) != a.kind:
            raise SystemExit(f"block {a.block} runs as {BLOCK_KIND.get(a.block)}, not {a.kind}")
        stars = stars["search_tail"] if a.block == "SEARCH-TAIL" else stars["blocks"][a.block]
    batch, n_batches = 1, 1
    if a.block in ("SEARCH", "SEARCH-TAIL"):
        stars, batch, n_batches = search_batch(stars, a.batch)
    run_block(a.block, a.kind, stars, a.threshold, a.out, a.procs,
              ctx_files=json.load(open(a.ctx)), batch=batch, n_batches=n_batches,
              stars_file={"path": os.path.abspath(a.stars), "sha256": sha(a.stars)})
    if a.kind != "inverted":
        post_block(a.out, a.kind)


if __name__ == "__main__":
    main()
