"""Calls to the two outside tools, each in its own environment (RULES_V2.md, TR and LEO).

Neither one passes or fails a signal. When a call fails or times out, the result is UNAVAILABLE.
"""
import json
import os
import re
import shutil
import subprocess
import tempfile

import numpy as np
from astropy.io import fits

import lc as L
import net
from lc import v1

ROOT = L.ROOT
HERE = os.path.dirname(os.path.abspath(__file__))
LEO_PY = os.path.join(ROOT, "v2", "vetters", "leo", ".venv", "bin", "python")
TR_PY = os.path.join(ROOT, "v2", "vetters", "triceratops", ".venv", "bin", "python")
LEO_TIMEOUT = 900  # seconds for one signal
TR_TIMEOUT = 3600
TR_SEEDS_TIMEOUT = 7200  # 5 seeds on one target: setup up to 1,027 s and 5 calc_probs of up to 237 s
#                          were measured on 2026-12-19
EXPTIME_200S_D = 200 / 86400


THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS")


TMP_PREFIX = "v2ext_"
OLD_PREFIXES = ("v2ext_", "v2leo_", "v2tr_")  # names made before 2026-12-19, with no PID
TMP_ROOT = os.environ.get("V2_TMP_ROOT") or None  # another temporary folder


def _tmpdir(kind, tmp=None):
    """A work folder named v2ext_<pid>_<kind>_..., so a sweep can tell a dead runner's folder.
    Each caller removes its folder in a finally."""
    return tempfile.mkdtemp(prefix=f"{TMP_PREFIX}{os.getpid()}_{kind}_", dir=tmp or TMP_ROOT)


def _pid_alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def sweep_tmp(tmp=None):
    """Remove the work folders of dead runners. A killed process skips its finally, so its folder
    stays until this sweep, which runs at the start of each run. A v2ext_<pid>_ folder whose PID
    is alive stays. A folder of an old name, with no PID, was made before 2026-12-19 and goes.
    Returns (removed, kept)."""
    tmp = tmp or TMP_ROOT or tempfile.gettempdir()
    removed = kept = 0
    for name in sorted(os.listdir(tmp)):
        path = os.path.join(tmp, name)
        if not name.startswith(OLD_PREFIXES) or not os.path.isdir(path):
            continue
        m = re.match(r"v2ext_(\d+)_", name)
        if m and _pid_alive(int(m.group(1))):
            kept += 1
            continue
        shutil.rmtree(path, ignore_errors=True)
        removed += 1
    return removed, kept


STDOUT_LINES = 20  # the last lines of a child's stdout kept in its result


def _tail(text):
    return (text or "").splitlines()[-STDOUT_LINES:]


def _run(py, args, timeout, threads=None):
    """(return code or None on timeout, stderr tail, last STDOUT_LINES lines of stdout)."""
    work = _tmpdir("run")
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONWARNINGS="ignore")
    if threads:  # TR runs one at a time in the batch step, so it may use every core
        env.update({v: str(threads) for v in THREAD_VARS})
    try:
        p = subprocess.run([py, "-I", *args], cwd=work, env=env, timeout=timeout,
                           capture_output=True, text=True)
        return p.returncode, p.stderr[-1500:], _tail(p.stdout)
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode(errors="replace") if isinstance(e.stdout, bytes) else e.stdout
        return None, f"timeout after {timeout} s", _tail(out)
    finally:
        shutil.rmtree(work, ignore_errors=True)


TIC_COLS = ["rad", "e_rad", "mass", "e_mass", "Teff", "e_Teff", "logg"]


def tic_values(tic):
    """TIC v8.2 radius, mass, Teff and log g with their errors, cached in data/cache/tic/."""
    path = os.path.join(net.CACHE, "tic", f"{tic}.json")
    if os.path.exists(path):
        return json.load(open(path))
    from astroquery.mast import Catalogs
    try:
        with net.slot("mast"), net.wall_limit(net.WALL):
            r = Catalogs.query_criteria(catalog="Tic", ID=int(tic))
    except Exception as e:
        raise net.Unavailable(f"TIC query: {type(e).__name__}: {e}"[:300])
    if len(r) == 0:
        return None
    row = {c: (float(r[c][0]) if r[c][0] is not None and np.isfinite(float(r[c][0])) else None)
           for c in TIC_COLS}
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(row, open(path, "w"))
    return row


def leo_star(star):
    """Stellar values LEO reads: radius, mass, density (solar units) and Teff, with their TIC
    errors. None when one is missing."""
    v = tic_values(star["tic"])
    if v is None or any(v.get(c) is None for c in TIC_COLS):
        return None
    return {"rad": v["rad"], "mass": v["mass"], "rho": v["mass"] / v["rad"] ** 3,
            "Teff": v["Teff"], "logg": v["logg"], "e_rad": v["e_rad"], "e_mass": v["e_mass"],
            "e_Teff": v["e_Teff"]}


def leo(star, sig):
    """LEO-vetter on the signal's flattened light curve and ephemeris."""
    try:
        s = leo_star(star)
    except net.Unavailable as e:
        return {"result": net.UNAVAILABLE, "detail": str(e)}
    if s is None:
        return {"result": net.NO_DATA, "detail": "a TIC radius, mass, Teff or log g, or its error, is missing"}
    flat, raw = sig["_flat"], sig["_raw"]
    t = np.asarray(flat.time.value, float)
    f, e = v1.vals(flat.flux), v1.vals(flat.flux_err)
    rt = np.asarray(raw.time.value, float)
    r = np.interp(t, rt, v1.vals(raw.flux))
    ok = np.isfinite(f) & np.isfinite(e) & np.isfinite(r)
    work_in = _tmpdir("leo")
    try:
        npz, sj, out = (os.path.join(work_in, n) for n in ("in.npz", "star.json", "out.json"))
        np.savez(npz, tic=star["tic"], time=t[ok], raw=r[ok], flux=f[ok], flux_err=e[ok],
                 per=sig["period"], epo=sig["t0"], dur=sig["duration"])
        json.dump(s, open(sj, "w"))
        code, err, _ = _run(LEO_PY, [os.path.join(HERE, "ext", "leo_run.py"), npz, sj, out],
                            LEO_TIMEOUT)
        if code != 0 or not os.path.exists(out):
            return {"result": net.UNAVAILABLE, "detail": err}
        return json.load(open(out))
    finally:
        shutil.rmtree(work_in, ignore_errors=True)


def apertures(star):
    """The optimal-aperture pixels of each search sector, [col, row], from the APERTURE
    extension of the TESS-SPOC light-curve file (bit 2), as TRICERATOPS reads SPOC files."""
    aps = []
    for s in star["search_sectors"]:
        with fits.open(L.v1ffi.lc_path(star["tic"], s)) as h:
            a = h["APERTURE"].data.astype(int)
            c0, r0 = h["APERTURE"].header["CRVAL1P"], h["APERTURE"].header["CRVAL2P"]
        rows, cols = np.nonzero(a & 2)
        aps.append(np.column_stack([cols + c0, rows + r0]).tolist())
    return aps


TR_BINS = 200  # a TR input of more points is binned in phase to this many


def tr_input(star, sig):
    """The input of one TRICERATOPS run, built in the worker that holds the light curve. The
    folded light curve within 2 durations of mid-transit (TLS keeps T14 under 0.12 P, so the
    window never wraps) goes to TR as it is when it holds TR_BINS points or fewer. A larger window
    is binned to TR_BINS points in phase, and empty bins are dropped. A bin is then duration/50."""
    flat = sig["_flat"]
    t = np.asarray(flat.time.value, float)
    x = v1.phase_time(t, sig["period"], sig["t0"])
    f = v1.vals(flat.flux)
    ok = (np.abs(x) < 2 * sig["duration"]) & np.isfinite(f)
    x, f = x[ok], f[ok]
    if x.size <= TR_BINS:
        xb, fb = x, f
    else:
        k = np.clip(np.digitize(x, np.linspace(x.min(), x.max(), TR_BINS + 1)) - 1, 0, TR_BINS - 1)
        n = np.bincount(k, minlength=TR_BINS)
        xb = np.bincount(k, x, TR_BINS)[n > 0] / n[n > 0]
        fb = np.bincount(k, f, TR_BINS)[n > 0] / n[n > 0]
    oot = np.abs(xb) >= 0.75 * sig["duration"]  # outside v1.in_transit(..., 1.5)
    return {"tic": star["tic"], "sectors": star["search_sectors"], "apertures": apertures(star),
            "depth": sig["depth"], "time": xb.tolist(), "flux": fb.tolist(),
            "flux_err": float(np.std(fb[oot])) if oot.sum() > 1 else float("nan"),
            "period": sig["period"], "duration": sig["duration"], "exptime_d": EXPTIME_200S_D,
            "cache_dir": os.path.join(ROOT, "data", "triceratops_cache")}


def tr_run(inp):
    """TRICERATOPS FPP and NFPP, information only. One run at a time (TRILEGAL)."""
    if not inp["time"] or not np.isfinite(inp["flux_err"]):
        return {"result": net.UNAVAILABLE, "cause": "too few points", "cause_class": "final",
                "detail": f"{len(inp['time'])} points near transit, under 2 of them out of transit"}
    work_in = _tmpdir("tr")
    try:
        ip, out = os.path.join(work_in, "in.json"), os.path.join(work_in, "out.json")
        json.dump(inp, open(ip, "w"))
        with net.slot("trilegal"):
            code, err, tail = _run(TR_PY, [os.path.join(HERE, "ext", "tr_run.py"), ip, out],
                                   TR_SEEDS_TIMEOUT if inp.get("seeds") else TR_TIMEOUT,
                                   threads=os.cpu_count())
        if code != 0 or not os.path.exists(out):  # a timeout or a crash, mostly network
            return {"result": net.UNAVAILABLE, "cause": "timeout" if code is None else "crash",
                    "cause_class": "retryable", "detail": err, "stdout_tail": tail}
        return {"result": "info", **json.load(open(out)), "stdout_tail": tail}
    finally:
        shutil.rmtree(work_in, ignore_errors=True)
