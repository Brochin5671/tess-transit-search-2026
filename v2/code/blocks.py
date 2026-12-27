"""Build every v2 block from catalogues only (RULES_V2.md, "Data", "Star list", "Blocks").

    python blocks.py lists            fetch today's TOI, CTOI and confirmed-planet lists
    python blocks.py build            work out every block and print the counts; writes nothing
    python blocks.py build --write    also write results/v2_blocks.json, once (never overwritten)

No light curve is read. The TIC values come from one bulk TIC query by ID (batches of 1,000, each
reply saved, so a second build reads the saved replies). The TOI, CTOI and planet lists must be
dated the day of the build (RULES_V2.md line 27).
"""
import argparse
import glob
import hashlib
import io
import json
import multiprocessing as mp
import os
import sys
import time

import numpy as np
import pandas as pd

import lc as L
import net
from lc import v1, v1ffi

ROOT = L.ROOT
SEED = 20261219  # RULES_V2.md line 33, the same as run.SEED
OUT = os.environ.get("V2_BLOCKS_OUT") or os.path.join(ROOT, "results", "v2_blocks.json")
RULES = os.path.join(ROOT, "v2", "RULES_V2.md")
CAT = os.path.join(ROOT, "data", "catalogs")
V2CAT = os.path.join(CAT, "v2")
TIC_DIR = os.path.join(V2CAT, "tic_batches")
CATS_DATE = "2026-12-19"  # local copies of the EB catalogues (code/cats.py)
DATES = os.path.join(CAT, "tess_sector_dates_2026-12-15.json")

CAL = [("IA", 600), ("IB", 600), ("INJ", 600), ("I-r", 1200), ("INJ-r", 600)]  # RULES line 36
EB_SIZE = 300  # EB and EB-r, each
HALVES = {"I-r": 2}  # I-r is two draws of 600, each split by run length
def i_r_halves():
    """Which half of I-r sets the threshold again and which checks it (RULES line 41)."""
    n = dict(CAL)["I-r"]
    return {"sets the threshold": [0, n // 2], "checks it": [n // 2, n]}
BINS = (("2", 2, 2), ("3-5", 3, 5), ("6+", 6, 99))  # RULES line 45, search-run length
TEFF_MAX, RAD_MAX = 3900.0, 0.7  # RULES line 21
BAD_DISP = {"DUPLICATE", "ARTIFACT"}  # RULES line 22
EB_MATCH_ARCSEC = 2.0  # RULES line 61
TIC_BATCH = 1000
TIC_COLS = ["ID", "GAIA", "ra", "dec", "pmRA", "pmDEC", "Tmag", "Teff", "logg", "rad", "mass",
            "rho", "lumclass", "disposition"]
LIST_URLS = {
    "exofop_toi": "https://exofop.ipac.caltech.edu/tess/json/tois.csv",
    "exofop_ctoi": "https://exofop.ipac.caltech.edu/tess/json/ctois.csv",
    "nasa_pscomppars": "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
}
NASA_QUERY = ("select pl_name,hostname,tic_id,gaia_dr3_id,pl_orbper,pl_tranmid,discoverymethod,ra,dec "
              "from pscomppars")


def log(*a):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), "|", *a, flush=True)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ------------------------------------------------------------------- lists of the day

def list_path(name, date):
    return os.path.join(V2CAT, f"{name}_{date}.csv")


def fetch_lists(date):
    """TOI, CTOI and confirmed-planet lists of `date`, fetched fresh (no cached reply)."""
    for name, url in LIST_URLS.items():
        p = list_path(name, date)
        if os.path.exists(p):
            log(name, "already fetched", p)
            continue
        params = {"query": NASA_QUERY, "format": "csv"} if name == "nasa_pscomppars" else None
        body = net.fetch("lists", url, params=params, use_cache=False, mirrors=[None])
        d = pd.read_csv(io.BytesIO(body))
        need = {"exofop_toi": ["TIC ID", "TOI", "TFOPWG Disposition", "Period (days)", "Epoch (BJD)",
                               "Duration (hours)", "Depth (ppm)"],
                "exofop_ctoi": ["TIC ID", "CTOI"], "nasa_pscomppars": ["tic_id", "pl_orbper"]}[name]
        miss = [c for c in need if c not in d.columns]
        if miss or len(d) < 1000:
            raise SystemExit(f"{name}: {len(d)} rows, missing columns {miss}")
        with open(p + ".tmp", "wb") as fh:
            fh.write(body)
        os.replace(p + ".tmp", p)
        log(name, len(d), "rows ->", p)


def load_lists(date):
    paths = {n: list_path(n, date) for n in LIST_URLS}
    miss = [p for p in paths.values() if not os.path.exists(p)]
    if miss:
        raise SystemExit(f"lists of {date} missing (run `blocks.py lists` that day): {miss}")
    toi = pd.read_csv(paths["exofop_toi"])
    ctoi = pd.read_csv(paths["exofop_ctoi"])
    pl = pd.read_csv(paths["nasa_pscomppars"])
    planets = {int(m) for m in pl["tic_id"].dropna().astype(str).str.extract(r"(\d+)")[0].dropna()}
    return toi, ctoi, planets, paths


# ------------------------------------------------------------------- sectors and runs

def sector_dates():
    d = json.load(open(DATES))
    return {int(k): (pd.Timestamp(v[0]), pd.Timestamp(v[1])) for k, v in d.items()}


def pmax_of(run, dates):
    """Longest period searched (RULES line 15): the smaller of 40 d and a third of the span,
    the span from the sector dates less the 0.5-d strip at each end (L1). The run-time value comes
    from the data (lc.p_max), so it may differ by about a day of span."""
    span = (dates[run[-1]][1] - dates[run[0]][0]).total_seconds() / 86400 - 2 * v1.EDGE_D
    return min(L.P_MAX, span / 3)


def plans():
    """Every TESS-SPOC star of sectors 27 to 86 with a search run of 2 or more and a hold-out
    (RULES lines 11 to 14): {tic: (run, hold, sectors from 27 to 86)}."""
    tic, sec = v1ffi.sector_table()
    starts = np.flatnonzero(np.r_[True, tic[1:] != tic[:-1]])
    out = {}
    for i, j in zip(starts, np.r_[starts[1:], len(tic)]):
        ss = [int(x) for x in sec[i:j]]
        run, hold = v1ffi.plan(ss)
        if len(run) >= 2 and hold is not None:
            out[int(tic[i])] = (run, int(hold), len(ss))
    return out


def run_bin(n):
    return next(name for name, lo, hi in BINS if lo <= n <= hi)


# ------------------------------------------------------------------- v1 stars

def v1_stars():
    """Every star of a v1 block, v1 target list or the v1 pilot (RULES lines 28 and 29), and the
    stars of v1's EB and EB-r (RULES line 62)."""
    blocks, eb = set(), set()
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "discovery_blocks*.json"))):
        for name, b in json.load(open(f))["blocks"].items():
            ids = {int(s["tic"]) for s in b}
            blocks |= ids
            if name in ("EB", "EB-r"):
                eb |= ids
    targets = set()
    for f in sorted(glob.glob(os.path.join(ROOT, "targets_*.csv"))):
        targets |= {int(x) for x in pd.read_csv(f)["TIC ID"].dropna()}
    pilot = {int(json.loads(x)["tic"]) for x in open(os.path.join(ROOT, "results", "pilot_ffi.jsonl"))
             if '"tic"' in x}
    return {"block": blocks, "target list": targets, "pilot": pilot, "eb": eb}


# ------------------------------------------------------------------- TIC

def _tic_batch(ids):
    """One batch of the bulk TIC query, saved under the hash of its IDs."""
    key = hashlib.sha1(",".join(map(str, ids)).encode()).hexdigest()
    p = os.path.join(TIC_DIR, f"{key}.csv")
    if os.path.exists(p):
        return p
    from astroquery.mast import Catalogs
    err = None
    for wait in (0, 10, 30, 90):
        time.sleep(wait)
        try:
            with net.slot("mast"), net.wall_limit(net.WALL):
                r = Catalogs.query_criteria(catalog="Tic", ID=[int(x) for x in ids])
            d = r[TIC_COLS].to_pandas()
            if len(d) < len(ids) * 0.99:
                raise net.Unavailable(f"TIC batch: {len(d)} rows for {len(ids)} IDs")
            os.makedirs(TIC_DIR, exist_ok=True)
            d.to_csv(p + f".{os.getpid()}.tmp", index=False)
            os.replace(p + f".{os.getpid()}.tmp", p)
            return p
        except Exception as e:  # noqa: BLE001  (retried, then raised)
            err = f"{type(e).__name__}: {e}"[:300]
    raise net.Unavailable(f"TIC batch of {len(ids)} IDs: {err}")


def tic_values(ids, procs=4):
    """TIC 8.2 values of `ids` from MAST, in batches of 1,000 sorted IDs, 4 at a time (the MAST
    slots). Returns a DataFrame indexed by TIC ID."""
    ids = sorted({int(x) for x in ids})
    batches = [ids[i:i + TIC_BATCH] for i in range(0, len(ids), TIC_BATCH)]
    t0, paths = time.time(), []
    with mp.get_context("fork").Pool(procs) as pool:
        for k, p in enumerate(pool.imap(_tic_batch, batches), 1):
            paths.append(p)
            if k % 50 == 0 or k == len(batches):
                log(f"TIC batches {k} of {len(batches)}, {time.time() - t0:.0f} s")
    d = pd.concat([pd.read_csv(p) for p in paths]) if paths else pd.DataFrame(columns=TIC_COLS)
    d["ID"] = d["ID"].astype(np.int64)
    d = d.drop_duplicates("ID").set_index("ID")
    lost = set(ids) - set(d.index)
    return d, sorted(lost)


def is_m_dwarf(row):
    return bool(np.isfinite(row["Teff"]) and row["Teff"] < TEFF_MAX
                and np.isfinite(row["rad"]) and row["rad"] < RAD_MAX)


def tic_cut(row):
    """None when the star stays on the star list, else the reason it is left out."""
    if row is None:
        return "not in TIC"
    if not is_m_dwarf(row):
        return "Teff or radius"
    if str(row["disposition"]).upper() in BAD_DISP:
        return "disposition"
    return None


# ------------------------------------------------------------------- draws

def shuffled(tics):
    order = np.array(sorted(int(t) for t in tics), dtype=np.int64)
    return [int(x) for x in order[np.random.default_rng(SEED).permutation(len(order))]]


def allocate(n, shares):
    """Split n in proportion to `shares` by largest remainder (ties to the earlier bin)."""
    tot = sum(shares)
    exact = [n * s / tot for s in shares]
    base = [int(np.floor(x)) for x in exact]
    rest = sorted(range(len(shares)), key=lambda i: (-(exact[i] - base[i]), i))
    for i in rest[:n - sum(base)]:
        base[i] += 1
    return base


def calibration_blocks(stars, entry):
    """Blocks 1 to 5 (RULES lines 45 and 46): random, stratified by run length, in proportion to
    the star list. Each bin is taken in the shuffled order of the whole list. Returns the blocks
    and the stars left for SEARCH."""
    order = shuffled(stars)
    pos = {t: i for i, t in enumerate(order)}
    by_bin = {b: [t for t in order if entry[t]["run_bin"] == b] for b, _, _ in BINS}
    shares = [len(by_bin[b]) for b, _, _ in BINS]
    need = sum(n for _, n in CAL)
    if need > len(order):
        raise SystemExit(f"{len(order)} stars on the star list, the calibration blocks need {need}")
    taken = {b: 0 for b in by_bin}
    out = {}
    for name, n in CAL:
        out[name] = []
        parts = HALVES.get(name, 1)
        for _ in range(parts):  # each part is its own draw, in proportion to the list
            part = []
            for (b, _, _), k in zip(BINS, allocate(n // parts, shares)):
                part += by_bin[b][taken[b]:taken[b] + k]
                taken[b] += k
            out[name] += [entry[t] for t in sorted(part, key=pos.get)]
    used = {s["tic"] for b in out.values() for s in b}
    rest = [t for t in order if t not in used]
    return out, rest, pos


def search_order(rest, entry, pos):
    """SEARCH (RULES lines 47 and 48): run length, longest first, then TESS-SPOC sectors from 27
    to 86, most first, then the shuffled order."""
    return [entry[t] for t in sorted(rest, key=lambda t: (-len(entry[t]["run"]),
                                                         -entry[t]["n_spoc_sectors"], pos[t]))]


# ------------------------------------------------------------------- K

def k_entries(toi, plan, dates, v1s):
    """Fresh known planets (RULES lines 52 to 56): TFOPWG CP or KP, a 200-s run of 2 or more, a
    hold-out, a period from 0.5 d to the longest period searched, and no star in a v1 block or
    target list. Any star type, 2-minute data allowed. One entry per planet (TIC + period)."""
    kp = toi[toi["TFOPWG Disposition"].isin(["CP", "KP"])]
    out, why = [], {}
    for _, r in kp.iterrows():
        t, P = int(r["TIC ID"]), float(r["Period (days)"])
        if t not in plan:
            reason = "no 200-s run of 2 or no hold-out"
        elif t in v1s["block"] or t in v1s["target list"]:
            reason = "v1 block or target list"
        elif not (np.isfinite(P) and L.P_MIN <= P <= pmax_of(plan[t][0], dates)):
            reason = "period out of range"
        else:
            run, hold, n = plan[t]
            out.append({"tic": t, "run": run, "hold": hold, "cat_period": P, "toi": str(r["TOI"]),
                        "disp": str(r["TFOPWG Disposition"]),
                        "cat_epoch_btjd": float(r["Epoch (BJD)"]) - 2457000.0,
                        "cat_duration_h": float(r["Duration (hours)"]),
                        "cat_depth_ppm": float(r["Depth (ppm)"]), "n_spoc_sectors": n,
                        "run_bin": run_bin(len(run)), "pmax_d": pmax_of(run, dates)})
            continue
        why[reason] = why.get(reason, 0) + 1
    keys = [(e["tic"], e["cat_period"]) for e in out]
    assert len(keys) == len(set(keys)), "two K entries share a TIC and period"
    return out, why


def k_split(entries, mdwarf):
    """K and K-r (RULES lines 54 and 55): in shuffled order, with the M dwarf hosts split evenly.
    A star's planets stay in one block, so K-r stays unseen."""
    stars = sorted({e["tic"] for e in entries})
    k, kr = [], []
    for group in ([t for t in stars if mdwarf.get(t)], [t for t in stars if not mdwarf.get(t)]):
        order = shuffled(group)
        half = (len(order) + 1) // 2
        k += order[:half]
        kr += order[half:]
    pos = {t: i for i, t in enumerate(shuffled(stars))}

    def block(ts):
        ts = set(ts)
        return sorted([dict(e, m_dwarf_host=bool(mdwarf.get(e["tic"]))) for e in entries if e["tic"] in ts],
                      key=lambda e: (pos[e["tic"]], e["cat_period"]))
    return block(k), block(kr)


# ------------------------------------------------------------------- EB

def eb_catalogue():
    """Gaia DR3 vari_eclipsing_binary (period 1/Freq, position at epoch 2016) and the VSX EB types
    of v1 `catalogs.vsx_is_eb` (position J2000, epoch taken as 2000), from the local copies."""
    import catalogs as v1cat
    g = pd.read_csv(os.path.join(V2CAT, f"gaia_dr3_veb_{CATS_DATE}.csv.gz"), dtype=str)
    v = pd.read_csv(os.path.join(V2CAT, f"vsx_{CATS_DATE}.csv.gz"), dtype=str)
    v = v[v["Type"].map(lambda x: bool(v1cat.vsx_is_eb(x)))]
    num = lambda s: pd.to_numeric(s, errors="coerce")  # noqa: E731
    out = [pd.DataFrame({"cat": "Gaia DR3 EB", "name": g["Source"], "P": 1.0 / num(g["Freq"]),
                         "ra": num(g["_RAJ2000"]), "dec": num(g["_DEJ2000"]), "epoch": 2016.0}),
           pd.DataFrame({"cat": "VSX", "name": v["Name"], "P": num(v["Period"]),
                         "ra": num(v["_RAJ2000"]), "dec": num(v["_DEJ2000"]), "epoch": 2000.0})]
    d = pd.concat(out, ignore_index=True)
    return d[np.isfinite(d["P"]) & (d["P"] > 0) & np.isfinite(d["ra"]) & np.isfinite(d["dec"])]


def eb_matches(tic, ebcat):
    """Stars of `tic` (TIC rows) within 2" of an EB entry, with the TIC position (epoch 2000) moved
    by its proper motion to the entry's epoch. The nearest entry of each catalogue counts. Gaia
    first, so a Gaia match keeps its period."""
    import cats
    from scipy.spatial import cKDTree
    found = {}
    for cat in ("Gaia DR3 EB", "VSX"):
        e = ebcat[ebcat["cat"] == cat].reset_index(drop=True)
        if e.empty or tic.empty:
            continue
        tree = cKDTree(cats._xyz(e["ra"], e["dec"]))
        dt = float(e["epoch"].iloc[0]) - 2000.0
        d0 = tic["dec"].to_numpy(float)
        dec = d0 + np.nan_to_num(tic["pmDEC"].to_numpy(float)) * dt / 3.6e6
        ra = tic["ra"].to_numpy(float) + np.nan_to_num(tic["pmRA"].to_numpy(float)) * dt / 3.6e6 / np.cos(np.radians(d0))
        ok = np.isfinite(ra) & np.isfinite(dec)
        dist, idx = tree.query(cats._xyz(ra[ok], dec[ok]))
        sep = 2 * np.degrees(np.arcsin(dist / 2)) * 3600
        for t, s_, k in zip(tic.index[ok], sep, idx):
            if s_ <= EB_MATCH_ARCSEC and int(t) not in found:
                found[int(t)] = {"eb_source": cat, "eb_name": str(e["name"].iloc[k]),
                                 "eb_period": float(e["P"].iloc[k]), "eb_sep_arcsec": float(s_)}
    return found


def eb_blocks(cands, entry, ebcat, tic):
    """EB and EB-r (RULES line 61 and change 6): Gaia DR3 and VSX EBs of any star type matched
    within 2", with a period in range. The 600 coolest by TIC Teff (ties and a missing Teff in the
    shuffled order, a missing Teff last) are split 300 and 300 in the shuffled order."""
    m = eb_matches(tic.loc[sorted(cands)], ebcat)
    ok = {t: v for t, v in m.items() if L.P_MIN <= v["eb_period"] <= entry[t]["pmax_d"]}
    pos = {t: i for i, t in enumerate(shuffled(ok))}
    teff = lambda t: entry[t]["teff"] if entry[t]["teff"] is not None and np.isfinite(entry[t]["teff"]) else np.inf  # noqa: E731
    coolest = sorted(ok, key=lambda t: (teff(t), pos[t]))[:2 * EB_SIZE]
    order = sorted(coolest, key=pos.get)
    kept = [dict(entry[t], **ok[t]) for t in order]
    hot = [entry[t]["teff"] for t in coolest]
    return kept[:EB_SIZE], kept[EB_SIZE:], {"matched": len(m), "period in range": len(ok),
                                            "teff_of_kept_max": max(hot) if hot else None}


def star_entry(t, plan, dates, row):
    run, hold, n = plan[t]
    num = lambda x: float(x) if x is not None and np.isfinite(x) else None  # noqa: E731
    return {"tic": t, "run": run, "hold": hold, "n_spoc_sectors": n, "run_bin": run_bin(len(run)),
            "pmax_d": pmax_of(run, dates), "tmag": num(row["Tmag"]), "teff": num(row["Teff"]),
            "rad": num(row["rad"]), "mass": num(row["mass"])}


def near_pmax(entries, key):
    """Entries whose period lies within 0.5 d of the build's longest period, where the run's value
    from the data may differ."""
    return sum(abs(e[key] - e["pmax_d"]) <= 0.5 for e in entries)


def input_hashes(tic, ids):
    """SHA-256 of every input the blocks depend on. The TIC values are hashed
    as the rows used, sorted by ID."""
    h = hashlib.sha256()
    for s in v1ffi.SECTORS:
        h.update(open(v1ffi.list_path(s), "rb").read())
    rows = tic.loc[sorted(i for i in ids if i in tic.index), TIC_COLS[1:]].to_csv().encode()
    return {"spoc_2min_tics": sha(v1ffi.TWO_MIN_PATH), "tess_spoc_target_lists_27_86": h.hexdigest(),
            "sector_dates": sha(DATES),
            "gaia_dr3_veb": sha(os.path.join(V2CAT, f"gaia_dr3_veb_{CATS_DATE}.csv.gz")),
            "vsx": sha(os.path.join(V2CAT, f"vsx_{CATS_DATE}.csv.gz")),
            "tic_rows_used": hashlib.sha256(rows).hexdigest()}


# ------------------------------------------------------------------- build

def build(date, write=False):
    if write and date != time.strftime("%Y-%m-%d"):
        raise SystemExit(f"--write needs today's lists, not those of {date} (RULES line 27)")
    t0 = time.time()
    dates = sector_dates()
    toi, ctoi, planets, list_paths = load_lists(date)
    plan = plans()
    log(len(plan), "TESS-SPOC stars with a run of 2 or more and a hold-out")
    two = v1ffi.two_min_tics()
    v1s = v1_stars()
    known = {"TOI": {int(x) for x in toi["TIC ID"].dropna()},
             "CTOI": {int(x) for x in ctoi["TIC ID"].dropna()}, "planet": planets}
    removed, cand = {}, []
    for t in plan:
        why = ("2-minute data" if t in two else
               next((f"{k} on the list of {date}" for k, s in known.items() if t in s), None) or
               next((f"v1 {k}" for k in ("block", "target list", "pilot") if t in v1s[k]), None))
        if why:
            removed[why] = removed.get(why, 0) + 1
        else:
            cand.append(t)
    log(len(cand), "stars before the TIC cut", removed)
    tic, lost = tic_values(cand)
    entry, every, cuts = {}, {}, {}
    for t in cand:
        row = tic.loc[t] if t in tic.index else None
        if row is not None:
            every[t] = star_entry(t, plan, dates, row)
        why = tic_cut(row)
        if why:
            cuts[why] = cuts.get(why, 0) + 1
            continue
        entry[t] = every[t]
    stars = sorted(entry)
    log(len(stars), "stars on the star list", cuts)

    # change 6: EB of any star type, coolest first; its M dwarfs leave the star list first
    eb, ebr, eb_counts = eb_blocks(sorted(every), every, eb_catalogue(), tic)
    eb_tics = {s["tic"] for s in eb + ebr}
    cal, rest, pos = calibration_blocks([t for t in stars if t not in eb_tics], entry)
    search = search_order(rest, entry, pos)
    # RULES lines 69 to 70 and 318 to 319: with no change round, I-r and INJ-r follow SEARCH as its
    # last batches, ranked by the same rule (run.py block "SEARCH-TAIL")
    tail = search_order([s["tic"] for n in ("I-r", "INJ-r") for s in cal[n]], entry, pos)

    k_all, k_why = k_entries(toi, plan, dates, v1s)
    ktic, klost = tic_values({e["tic"] for e in k_all})
    mdw = {t: is_m_dwarf(ktic.loc[t]) for t in ktic.index}
    k, kr = k_split(k_all, mdw)

    import run as R
    blocks = dict(cal, SEARCH=search, K=k, **{"K-r": kr}, EB=eb, **{"EB-r": ebr})
    sizes = {n: len(b) for n, b in blocks.items()}
    out = {"date": date, "built_at": time.strftime("%Y-%m-%d %H:%M:%S %z"), "seed": SEED,
           "rules_sha256": sha(RULES), "code_sha256": R.code_hash(),
           "lists": {n: {"path": os.path.relpath(p, ROOT), "sha256": sha(p)} for n, p in list_paths.items()},
           "eb_catalogues": CATS_DATE, "eb_from": "any star type, the 600 coolest (change 6)",
           "inputs_sha256": input_hashes(tic, set(cand)),
           "counts": {"plans": len(plan), "removed_before_tic": removed, "before_tic": len(cand),
                      "tic_missing": len(lost), "tic_cuts": cuts, "star_list": len(stars),
                      "star_list_by_bin": {b: sum(entry[t]["run_bin"] == b for t in stars) for b, _, _ in BINS},
                      "k_left_out": k_why, "k_planets": len(k_all), "k_stars": len({e["tic"] for e in k_all}),
                      "k_m_dwarf_hosts": sum(bool(v) for v in mdw.values()), "k_tic_missing": len(klost),
                      "eb": eb_counts,
                      "near_longest_period": {"K": near_pmax(k_all, "cat_period"),
                                              "EB": near_pmax(eb + ebr, "eb_period")},
                      "eb_teff": {n: sorted(s["teff"] for s in b_ if s["teff"] is not None)
                                  for n, b_ in (("EB", eb), ("EB-r", ebr))}},
           "sizes": sizes,
           "by_bin": {n: {b: sum(s["run_bin"] == b for s in blk) for b, _, _ in BINS} for n, blk in blocks.items()},
           "k_tr_sample": [list(x) for x in R.k_tr_sample(k)],
           "search_tail": tail,
           "i_r_halves": i_r_halves(),
           "blocks": blocks}
    check(out, set(stars))
    log("sizes", json.dumps(sizes), f"in {time.time() - t0:.0f} s")
    if write:
        write_out(out)
    return out


def write_out(out, path=None):
    """Write the blocks once (RULES line 34). An existing file is never replaced. The path is read
    when called, so a test that sets `OUT` never reaches the real file."""
    path = path or OUT
    if os.path.exists(path):
        raise SystemExit(f"{path} exists; the blocks are written once (RULES line 34)")
    with open(path + ".tmp", "w") as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    os.link(path + ".tmp", path)  # fails if another build wrote it meanwhile
    os.remove(path + ".tmp")
    log("wrote", path, sha(path))


def check(out, star_list):
    """Assertions on a built set of blocks, before it is written."""
    b = out["blocks"]
    m_blocks = [n for n, _ in CAL] + ["SEARCH"]
    for n, size in CAL:
        assert len(b[n]) == size, (n, len(b[n]))
    seen = {}
    for n in m_blocks + ["EB", "EB-r"]:
        for s in b[n]:
            assert s["tic"] not in seen, f"TIC {s['tic']} in {seen.get(s['tic'])} and {n}"
            seen[s["tic"]] = n
    for n in m_blocks:  # every IA to SEARCH star is on v2's own star list
        assert all(s["tic"] in star_list for s in b[n]), n
    k_tics = {s["tic"] for n in ("K", "K-r") for s in b[n]}
    assert not k_tics & set(seen), "a K star is in another block"
    assert not {s["tic"] for s in b["K"]} & {s["tic"] for s in b["K-r"]}, "a star in K and K-r"
    assert len(out["k_tr_sample"]) == min(30, len(b["K"]))
    assert len(b["EB"]) == len(b["EB-r"]) == EB_SIZE, ("EB", len(b["EB"]), "EB-r", len(b["EB-r"]))
    ir = b["I-r"]  # two halves of 600, each split by run length
    halves = [[s["run_bin"] for s in ir[a:z]] for a, z in out.get("i_r_halves", i_r_halves()).values()]
    assert [len(h) for h in halves] == [len(ir) // 2] * 2 and len(ir) == dict(CAL)["I-r"], [len(h) for h in halves]
    assert all(abs(halves[0].count(x) - halves[1].count(x)) <= 1 for x, _, _ in BINS), "I-r halves"
    tail = out.get("search_tail", [])
    assert sorted(s["tic"] for s in tail) == sorted(s["tic"] for n in ("I-r", "INJ-r") for s in b[n])
    key = lambda s: (-len(s["run"]), -s["n_spoc_sectors"])  # noqa: E731
    for name, blk in (("SEARCH", b["SEARCH"]), ("search_tail", tail)):
        assert [key(s) for s in blk] == sorted(key(s) for s in blk), f"{name} is not in rank order"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("lists", "build"))
    ap.add_argument("--date", default=time.strftime("%Y-%m-%d"))
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    if a.step == "lists":
        fetch_lists(a.date)
    else:
        build(a.date, write=a.write)


if __name__ == "__main__":
    sys.exit(main())
