"""TESS-SPOC FFI light curves for the discovery version (PLAN_DISCOVERY.md, section 1).

Target lists come from https://archive.stsci.edu/hlsps/tess-spoc/target_lists/ and light curves
from fixed MAST URLs, so no MAST search is needed to find a file."""
import os
import re
import urllib.error
import urllib.request

import lightkurve as lk
import numpy as np

import lib

ROOT = lib.ROOT
LIST_DIR = os.path.join(ROOT, "data", "catalogs", "tess_spoc")
FFI_DIR = os.path.join(ROOT, "data", "ffi")
LIST_URL = "https://archive.stsci.edu/hlsps/tess-spoc/target_lists/s{:04d}.csv"
LC_URI = "mast:HLSP/tess-spoc/s{s:04d}/target/{a}/{b}/{c}/{d}/hlsp_tess-spoc_tess_phot_{tid}-s{s:04d}_tess_v1_lc.fits"
LC_URL = "https://mast.stsci.edu/api/v0.1/Download/file/?uri="
SECTORS = range(27, 87)  # 10-min FFIs from 27, 200-s FFIs from 56
TWO_MIN_URL = "https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{}_lc.sh"
TWO_MIN_PATH = os.path.join(ROOT, "data", "catalogs", "spoc_2min_tics.npz")
FIRST_200S = 56
MAX_RUN = 13


def list_path(s):
    return os.path.join(LIST_DIR, f"s{s:04d}.npy")


def fetch_lists():
    """TIC IDs of each sector's TESS-SPOC targets, kept as one small array per sector."""
    os.makedirs(LIST_DIR, exist_ok=True)
    for s in SECTORS:
        if os.path.exists(list_path(s)):
            continue
        with urllib.request.urlopen(LIST_URL.format(s), timeout=300) as r:
            lines = r.read().decode().splitlines()
        ids = np.array([int(x.split(",")[0]) for x in lines if x and not x.startswith("#")],
                       dtype=np.int64)
        np.save(list_path(s) + ".tmp.npy", ids)
        os.replace(list_path(s) + ".tmp.npy", list_path(s))


def fetch_2min(last=200):
    """TIC IDs with a SPOC 2-minute light curve in any sector, from MAST's bulk download scripts
    (one per sector, sector 1 up to the first sector without a script). Replaces one MAST search
    per star."""
    if os.path.exists(TWO_MIN_PATH):
        return
    ids, sectors = set(), []
    for s in range(1, last + 1):
        try:
            with urllib.request.urlopen(TWO_MIN_URL.format(s), timeout=300) as r:
                text = r.read().decode()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                break
            raise
        ids.update(int(m) for m in re.findall(r"-s\d{4}-(\d{16})-", text))
        sectors.append(s)
    np.savez(TWO_MIN_PATH + ".tmp.npz", tic=np.array(sorted(ids), dtype=np.int64),
             sectors=np.array(sectors))
    os.replace(TWO_MIN_PATH + ".tmp.npz", TWO_MIN_PATH)


def two_min_tics():
    return set(np.load(TWO_MIN_PATH)["tic"].tolist())


def sector_table():
    """Sorted (tic, sector) pairs over all sectors."""
    tic, sec = [], []
    for s in SECTORS:
        ids = np.load(list_path(s))
        tic.append(ids)
        sec.append(np.full(len(ids), s, dtype=np.int16))
    tic, sec = np.concatenate(tic), np.concatenate(sec)
    o = np.lexsort((sec, tic))
    return tic[o], sec[o]


def plan(sectors):
    """Search run: the longest run of consecutive 200-s sectors, at most MAX_RUN. Hold-out: the
    nearest 200-s sector outside it, later first, or else the nearest earlier 10-min sector."""
    s200 = sorted(s for s in sectors if s >= FIRST_200S)
    runs, cur = [], []
    for s in s200:
        if cur and s == cur[-1] + 1:
            cur.append(s)
        else:
            if cur:
                runs.append(cur)
            cur = [s]
    if cur:
        runs.append(cur)
    if not runs:
        return [], None
    run = max(runs, key=len)[:MAX_RUN]  # the first of the longest runs
    rest = [s for s in s200 if s not in run]
    later = [s for s in rest if s > run[-1]]
    earlier = [s for s in rest if s < run[0]]
    if later:
        return run, later[0]
    if earlier:
        return run, earlier[-1]
    ten = [s for s in sectors if s < FIRST_200S]
    return run, (max(ten) if ten else None)


def lc_path(tic, s):
    return os.path.join(FFI_DIR, f"s{s:04d}", f"tess-spoc_{tic}_s{s:04d}_lc.fits")


def download(tic, s):
    """One TESS-SPOC light curve, through the MAST slots and time limit of lib."""
    path = lc_path(tic, s)
    if os.path.exists(path):
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tid = f"{tic:016d}"
    uri = LC_URI.format(s=s, a=tid[0:4], b=tid[4:8], c=tid[8:12], d=tid[12:16], tid=tid)
    tmp = f"{path}.{os.getpid()}.tmp"

    def fetch():
        try:
            urllib.request.urlretrieve(LC_URL + uri, tmp)
        except BaseException:
            if os.path.exists(tmp):
                os.remove(tmp)
            raise
        os.replace(tmp, path)
    lib.with_time_limit(fetch)
    return path


def read(path):
    lc = lk.read(path, quality_bitmask="default")
    return lib.mask_orbit_edges(lib.clean(lc))


def load_star(tic, run, hold):
    """The same star dict as lib.load_star, from TESS-SPOC FFI files."""
    lcs = {s: read(download(tic, s)) for s in run + [hold]}
    meta = {k: lcs[run[0]].meta.get(k) for k in
            ["TEFF", "LOGG", "RADIUS", "TESSMAG", "CROWDSAP", "RA_OBJ", "DEC_OBJ"]}
    return {"tic": int(tic), "search_sectors": run, "holdout_sector": hold, "meta": meta,
            "search": [lcs[s] for s in run], "holdout": lcs[hold]}
