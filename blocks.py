"""Build every block of RULES_DISCOVERY.md from catalogues only, before any set runs.

    uv run python blocks.py      (writes results/discovery_blocks.json; refuses to overwrite it)
"""
import json
import os

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astroquery.mast import Catalogs

import catalogs
import ffi
import lib
import vet

ROOT = lib.ROOT
SEED = 20261216
SIZE = 300
K_HALF = 30
OUT = os.path.join(ROOT, "results", "discovery_blocks.json")
POOLS = {"A": (2, 5, 20.0), "B": (6, 13, 40.0)}  # run length from, to; longest period cap
ORDER = {"A": ["IA", "IB", "INJ-A", "IA-r", "IB-r", "INJ-A-r", "SEARCH-A"],
         "B": ["IC", "ID", "INJ-B", "IC-r", "ID-r", "INJ-B-r", "SEARCH-B"]}
TMAG = (10.0, 13.5)
BAD_DISP = {"DUPLICATE", "ARTIFACT"}
DATES = catalogs.path(f"tess_sector_dates_{catalogs.DATE}.json")


def sector_dates():
    d = json.load(open(DATES))
    return {int(k): (pd.Timestamp(v[0]), pd.Timestamp(v[1])) for k, v in d.items()}


def span_days(run, dates):
    """Search span from the sector dates, less the 0.5-day edge strip at each end."""
    return (dates[run[-1]][1] - dates[run[0]][0]).total_seconds() / 86400 - 2 * lib.EDGE_D


def pmax(pool, run, dates):
    return min(POOLS[pool][2], span_days(run, dates) / 3)


def period_ok(P, pool, run, dates):
    return lib.P_MIN <= P <= pmax(pool, run, dates) and not lib.near_orbit(P)


def tic_values(tics, batch=1000):
    """Tmag, radius and disposition from TIC 8.2, in bulk queries by ID."""
    rows = []
    for i in range(0, len(tics), batch):
        r = lib.with_time_limit(Catalogs.query_criteria, catalog="Tic", ID=list(tics[i:i + batch]))
        rows.append(r[["ID", "Tmag", "rad", "disposition"]].to_pandas())
    d = pd.concat(rows)
    d["ID"] = d["ID"].astype(np.int64)
    return d.set_index("ID")


def tic_cut(row):
    """None when the star passes, else the reason it is left out."""
    if row is None:
        return "not in TIC"
    if not (np.isfinite(row["Tmag"]) and TMAG[0] <= row["Tmag"] <= TMAG[1]):
        return "Tmag"
    if not (np.isfinite(row["rad"]) and row["rad"] <= 3.0):
        return "radius"
    if str(row["disposition"]).upper() in BAD_DISP:
        return "disposition"
    return None


def fill(order, want, info, reasons, batch=1000):
    """Walk `order` (TIC IDs, shuffled), query TIC in batches, keep stars passing the cuts."""
    kept, i = [], 0
    while len(kept) < want and i < len(order):
        chunk = order[i:i + batch]
        i += batch
        tv = tic_values(chunk)
        for t in chunk:
            row = tv.loc[t] if t in tv.index else None
            if isinstance(row, pd.DataFrame):
                row = row.iloc[0]
            why = tic_cut(row)
            if why:
                reasons[why] = reasons.get(why, 0) + 1
                continue
            kept.append({**info[t], "tic": int(t), "tmag": float(row["Tmag"]),
                         "rad": float(row["rad"])})
            if len(kept) == want:
                break
    return kept


def setup():
    """Pool membership, exclusions and eligible stars, from catalogues only."""
    dates = sector_dates()
    tic, sec = ffi.sector_table()
    starts = np.flatnonzero(np.r_[True, tic[1:] != tic[:-1]])
    info = {}
    for i, j in zip(starts, np.r_[starts[1:], len(tic)]):
        run, hold = ffi.plan([int(x) for x in sec[i:j]])
        if hold is None:
            continue
        for p, (lo, hi, _) in POOLS.items():
            if lo <= len(run) <= hi:
                info[int(tic[i])] = {"pool": p, "run": run, "hold": hold}
    D = catalogs.DATE
    two = ffi.two_min_tics()
    toi = pd.read_csv(catalogs.path(f"exofop_toi_{D}.csv"))
    ctoi = pd.read_csv(catalogs.path(f"exofop_ctoi_{D}.csv"))
    pl = pd.read_csv(catalogs.path(f"nasa_pscomppars_{D}.csv"))
    planets = {int(m) for m in pl["tic_id"].dropna().str.extract(r"(\d+)")[0]}
    pilot = {json.loads(x)["tic"] for x in open(os.path.join(ROOT, "results", "pilot_ffi.jsonl"))
             if json.loads(x).get("stage") == "screen"}
    known = set(toi["TIC ID"]) | set(ctoi["TIC ID"]) | planets
    excluded = {"2-minute data": two, "TOI, CTOI or planet": known, "pilot": pilot}
    removed = {k: 0 for k in excluded}
    eligible = {p: [] for p in POOLS}
    for t, v in info.items():
        why = next((k for k, x in excluded.items() if t in x), None)
        if why:
            removed[why] += 1
        else:
            eligible[v["pool"]].append(t)
    return {"dates": dates, "info": info, "two": two, "toi": toi, "known": known,
            "pilot": pilot, "eligible": eligible, "removed": removed}


def shuffled(tics):
    order = np.array(sorted(tics), dtype=np.int64)
    return order[np.random.default_rng(SEED).permutation(len(order))]


def eb_blocks(S, used, out):
    """EB and EB-r: Gaia DR3 and VSX eclipsing binaries matched within 2" to pool stars not in
    another block. The Gaia period is used when both match. Pool B stars may have 2-minute data;
    only their TESS-SPOC FFI light curves are searched (changes of 2026-12-15 and 2026-12-16)."""
    info = S["info"]
    pool_b_two = {t for t, v in info.items() if v["pool"] == "B" and t in S["two"]
                  and t not in S["known"] and t not in S["pilot"]}
    cand = ({t for p in POOLS for t in S["eligible"][p]} | pool_b_two) - used
    pos = pd.read_csv(catalogs.path(f"tess_spoc_positions_{catalogs.DATE}.csv.gz"))
    pos = pos[pos["tic"].isin(cand)].reset_index(drop=True)
    here = SkyCoord(pos["ra"].values * u.deg, pos["dec"].values * u.deg)
    ctx = vet.context()
    found = {}
    for key, name in (("eb1", "Gaia DR3 EB"), ("eb2", "VSX")):
        per = np.asarray(ctx[f"{key}_per"], float)
        ok = np.isfinite(per) & (per > 0)
        cra, cdec = np.asarray(ctx[f"{key}_ra"], float)[ok], np.asarray(ctx[f"{key}_dec"], float)[ok]
        idx, sep, _ = here.match_to_catalog_sky(SkyCoord(cra * u.deg, cdec * u.deg))
        for k in np.flatnonzero(sep.arcsec <= 2.0):
            t = int(pos["tic"].iloc[k])
            if t not in found:  # Gaia first, so a Gaia match keeps its period
                found[t] = {"eb_source": name, "eb_period": float(per[ok][idx[k]]),
                            "eb_sep_arcsec": float(sep.arcsec[k])}
        print(name, "matches", sum(v["eb_source"] == name for v in found.values()), flush=True)
    ebinfo = {t: {**info[t], **v, "two_minute": t in S["two"]} for t, v in found.items()
              if period_ok(v["eb_period"], info[t]["pool"], info[t]["run"], S["dates"])}
    out["eb_matches"] = {"any": len(found), "period in range": len(ebinfo),
                         "by pool": {p: sum(1 for x in ebinfo.values() if x["pool"] == p)
                                     for p in POOLS},
                         "pool B with 2-minute data": sum(1 for x in ebinfo.values()
                                                          if x["pool"] == "B" and x["two_minute"])}
    reasons = {}
    kept = fill(shuffled(ebinfo), 2 * SIZE, ebinfo, reasons)
    out["blocks"]["EB"], out["blocks"]["EB-r"] = kept[:SIZE], kept[SIZE:]
    out["tic_cuts"]["EB"] = reasons
    print("EB", out["eb_matches"], "kept", len(kept), reasons, flush=True)
    return {s["tic"] for s in kept}


def k_blocks(S, used, out):
    """K and K-r: known planets, one TOI per star, TOI and planet exclusions off. They may have
    2-minute data; only their TESS-SPOC FFI light curves are searched (change of 2026-12-15)."""
    toi, info = S["toi"], S["info"]
    kp = toi[toi["TFOPWG Disposition"].isin(["CP", "KP"])].sort_values("TOI").drop_duplicates("TIC ID")
    kinfo = {}
    for _, r in kp.iterrows():
        t = int(r["TIC ID"])
        if t in S["pilot"] or t not in info or t in used:
            continue
        P = float(r["Period (days)"])
        if np.isfinite(P) and period_ok(P, info[t]["pool"], info[t]["run"], S["dates"]):
            kinfo[t] = {**info[t], "toi": str(r["TOI"]), "disp": r["TFOPWG Disposition"],
                        "cat_period": P, "cat_epoch_btjd": float(r["Epoch (BJD)"]) - 2457000,
                        "cat_duration_h": float(r["Duration (hours)"]),
                        "cat_depth_ppm": float(r["Depth (ppm)"])}
    for p in POOLS:
        reasons = {}
        kept = fill(shuffled(t for t in kinfo if kinfo[t]["pool"] == p), 2 * K_HALF, kinfo, reasons)
        half = (len(kept) + 1) // 2
        out["blocks"][f"K-{p}"], out["blocks"][f"K-{p}-r"] = kept[:half], kept[half:]
        out["tic_cuts"][f"K-{p}"] = reasons
        print("K", p, "kept", len(kept), reasons, flush=True)


def write(out):
    out["sizes"] = {k: len(v) for k, v in out["blocks"].items()}
    with open(OUT + ".tmp", "w") as fh:
        json.dump(out, fh, indent=1)
    os.replace(OUT + ".tmp", OUT)
    print(json.dumps(out["sizes"]))


def main():
    if os.path.exists(OUT):
        raise SystemExit(f"{OUT} exists; blocks are fixed once written")
    S = setup()
    out = {"date": catalogs.DATE, "seed": SEED, "rules": "RULES_DISCOVERY.md, approved 2026-12-15",
           "pool_stars": {p: sum(1 for x in S["info"].values() if x["pool"] == p) for p in POOLS},
           "removed_before_tic": S["removed"], "blocks": {}, "tic_cuts": {}}
    used = set()
    for p in POOLS:
        reasons = {}
        kept = fill(shuffled(S["eligible"][p]), SIZE * len(ORDER[p]), S["info"], reasons)
        out["tic_cuts"][p] = reasons
        for k, name in enumerate(ORDER[p]):
            out["blocks"][name] = kept[k * SIZE:(k + 1) * SIZE]
        used |= {s["tic"] for s in kept}
        print(p, "eligible", len(S["eligible"][p]), "kept", len(kept), reasons, flush=True)
    used |= eb_blocks(S, used, out)
    k_blocks(S, used, out)
    write(out)


def rebuild_eb():
    """Rebuild only EB and EB-r in the existing file; every other block stays as it is."""
    out = json.load(open(OUT))
    keep = {k: v for k, v in out["blocks"].items() if k not in ("EB", "EB-r")}
    used = {s["tic"] for v in keep.values() for s in v}
    eb_blocks(setup(), used, out)
    assert all(out["blocks"][k] == v for k, v in keep.items())
    out["eb_rebuilt"] = "2026-12-16, pool B EB stars may have 2-minute data"
    write(out)


if __name__ == "__main__":
    import sys
    rebuild_eb() if "--eb-only" in sys.argv else main()
