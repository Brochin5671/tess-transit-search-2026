"""Vetting tests V1 to V10 of RULES_DISCOVERY.md, for one signal of one star.

`vet(star, r, ctx)` returns the fails, the flags and a status for each test. The catalogues are
read from data/catalogs/ (catalogs.py). Gaia cones are cached per star by `gaia_cone`, and are
fetched for every star of a block before that block runs. QLP light curves and SPOC DV results
are fetched only for signals that pass detection, as the rules say.
"""
import json
import os
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import lightkurve as lk
import numpy as np
import pandas as pd

import catalogs
import ffi
import lib

D = catalogs.DATE
ARCSEC = 1 / 3600
PIX2 = 42.0  # arcsec, 2 TESS pixels
CONE = 2.5 / 60  # degrees, V2
TPS = 7.1  # SPOC's threshold, V9 and V10
REVIEWED_BY = pd.Timestamp("2026-08-17")  # 2026-12-15 less the 120-day lag (V9 rule 1)
GAIA_DIR = os.path.join(lib.ROOT, "data", "catalogs", f"gaia_cones_{D}")
DV_DIR = os.path.join(lib.ROOT, "data", "spoc_ffi_dv")
QLP_DIR = os.path.join(lib.ROOT, "data", "qlp")
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
MAST_FILE = "https://mast.stsci.edu/api/v0.1/Download/file/?uri="


# ------------------------------------------------------------------- catalogues

# The change round (2026-12-17) keeps only VSX EB types in V1, so it has its own folder. The
# folder before it, vet_context_{D}, is kept for the runs of steps 2 and 3.
CTX_DIR = os.path.join(lib.ROOT, "data", "catalogs", f"vet_context_{D}_round")
EB_NAMES = ("TESS EB", "Gaia DR3 EB", "VSX")


def build_context():
    """Write every catalogue the tests read as plain fixed-type arrays, one .npy file each, sorted
    for binary search. Workers open them memory-mapped, so they share one copy."""
    if os.path.exists(os.path.join(CTX_DIR, "done")):
        return
    a = {}

    def eb(key, ra, dec, per):
        ra, dec, per = (np.asarray(x, float) for x in (ra, dec, per))
        o = np.argsort(dec)
        a[f"{key}_ra"], a[f"{key}_dec"], a[f"{key}_per"] = ra[o], dec[o], per[o]
    tess = pd.read_csv(catalogs.path(f"tess_ebs_{D}.csv"))
    eb("eb0", tess["ra"], tess["dec"], tess["period"])
    g = pd.read_csv(catalogs.path(f"gaia_dr3_eb_{D}.csv.gz"))
    eb("eb1", g["ra"], g["dec"], 1.0 / g["frequency"])  # epoch 2016 positions, no proper motion
    v = catalogs.load_vsx()
    v = v[v["Type"].map(catalogs.vsx_is_eb)]
    eb("eb2", v["RAJ2000"], v["DEJ2000"], v["Period"])
    del g, v
    toi = pd.read_csv(catalogs.path(f"exofop_toi_{D}.csv"))
    ctoi = pd.read_csv(catalogs.path(f"exofop_ctoi_{D}.csv"))
    pl = pd.read_csv(catalogs.path(f"nasa_pscomppars_{D}.csv"))
    pl_tic = pd.to_numeric(pl["tic_id"].str.extract(r"(\d+)")[0], errors="coerce")
    k = pd.concat([
        pd.DataFrame({"tic": toi["TIC ID"], "ra": toi["RA"], "dec": toi["Dec"],
                      "per": toi["Period (days)"], "what": "TOI " + toi["TOI"].astype(str)}),
        pd.DataFrame({"tic": ctoi["TIC ID"], "ra": ctoi["RA"], "dec": ctoi["Dec"],
                      "per": ctoi["Period (days)"], "what": "CTOI " + ctoi["CTOI"].astype(str)}),
        pd.DataFrame({"tic": pl_tic, "ra": pl["ra"], "dec": pl["dec"], "per": pl["pl_orbper"],
                      "what": pl["pl_name"]})])
    for c in ("tic", "ra", "dec", "per"):
        k[c] = pd.to_numeric(k[c], errors="coerce")
    k = k.sort_values("dec")
    a["known_tic"], a["known_ra"], a["known_dec"], a["known_per"] = (
        k[c].to_numpy(float) for c in ("tic", "ra", "dec", "per"))
    a["known_what"] = k["what"].astype(str).to_numpy("U48")
    a["toi_tic"] = np.unique(toi["TIC ID"].to_numpy(np.int64))
    tce = pd.read_csv(os.path.join(lib.ROOT, "data", "catalogs", "spoc_tce_all.csv.gz"),
                      usecols=["ticid", "tce_period", "sector_last"]).sort_values("ticid")
    a["tce_tic"] = tce["ticid"].to_numpy(np.int64)
    a["tce_per"] = tce["tce_period"].to_numpy(float)
    a["tce_last"] = tce["sector_last"].to_numpy(np.int16)
    dv = pd.read_csv(catalogs.path(f"tess_spoc_dv_index_{D}.csv.gz")).sort_values("tic")
    a["dv_tic"] = dv["tic"].to_numpy(np.int64)
    a["dv_run"] = dv["run"].astype(str).to_numpy("U12")
    os.makedirs(CTX_DIR, exist_ok=True)
    for k, x in a.items():
        np.save(os.path.join(CTX_DIR, f"{k}.npy"), np.ascontiguousarray(x))
    open(os.path.join(CTX_DIR, "done"), "w").write(", ".join(sorted(a)))


def context():
    """The catalogues, memory-mapped (shared between processes through the page cache)."""
    build_context()
    c = {f[:-4]: np.load(os.path.join(CTX_DIR, f), mmap_mode="r")
         for f in os.listdir(CTX_DIR) if f.endswith(".npy")}
    dates = {int(k): pd.Timestamp(v[1]) for k, v in
             json.load(open(catalogs.path(f"tess_sector_dates_{D}.json"))).items()}
    c["ebs"] = [(n, c[f"eb{i}_ra"], c[f"eb{i}_dec"], c[f"eb{i}_per"]) for i, n in enumerate(EB_NAMES)]
    c["sector_end"] = dates
    return c


def rows_of(sorted_ids, tic):
    lo, hi = np.searchsorted(sorted_ids, [tic, tic + 1])
    return slice(lo, hi)


def near(ra0, dec0, ra, dec, radius_arcsec):
    """Indices of rows within the radius (dec must be sorted), and separations in arcsec."""
    r = radius_arcsec * ARCSEC
    lo, hi = np.searchsorted(dec, [dec0 - r, dec0 + r])
    band = np.arange(lo, hi)
    d1, d2 = np.radians(dec0), np.radians(np.asarray(dec[lo:hi], float))
    c = (np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) *
         np.cos(np.radians(np.asarray(ra[lo:hi], float) - ra0)))
    sep = np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600
    keep = sep <= radius_arcsec
    return band[keep], sep[keep]


def gaia_cone(tic, ra, dec):
    """Gaia DR3 sources within 2.5 arcmin, cached per star (fetched before a block runs)."""
    path = os.path.join(GAIA_DIR, f"{tic}.csv")
    if not os.path.exists(path):
        os.makedirs(GAIA_DIR, exist_ok=True)
        q = ("SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, ruwe FROM gaiadr3.gaia_source "
             f"WHERE 1=CONTAINS(POINT(ra, dec), CIRCLE({ra}, {dec}, {CONE}))")
        data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                       "QUERY": q}).encode()
        with urllib.request.urlopen(GAIA_TAP, data=data, timeout=120) as r:
            raw = r.read()
        open(path + ".tmp", "wb").write(raw)
        os.replace(path + ".tmp", path)
    return pd.read_csv(path)


# ------------------------------------------------------------------- light-curve helpers

def snr_at(t, f, P, t0, dur):
    """Full transits, box depth and its red-noise error at a fixed ephemeris (as lib does)."""
    if len(t) < 100:
        return 0, np.nan, np.nan
    cad = np.median(np.diff(t))
    eps, _, n_i = lib.box_depths(t, f, P, t0, dur)
    full = n_i >= 0.5 * dur / cad
    n_tr, n_in = int(full.sum()), int(n_i[full].sum())
    if n_tr == 0:
        return 0, np.nan, np.nan
    oot = ~lib.in_transit(t, P, t0, dur, scale=lib.mask_scale(P, dur, 3.0))
    sw, sr, _ = lib.noise_model(t, f, oot, dur)
    use = lib.in_transit(t, P, t0, dur) & np.isin(lib.epoch_index(t, P, t0), eps[full])
    return n_tr, float(1 - np.mean(f[use])), float(lib.depth_err(sw, sr, n_in, n_tr))


def masked_flat(lc, P, t0, dur):
    m = lib.in_transit(lc.time.value, P, t0, dur, scale=lib.mask_scale(P, dur))
    fl = lib.flatten(lc, lib.WINDOW_FACTOR * dur, mask=m)
    return np.asarray(fl.time.value, float), lib.vals(fl.flux)


def sector_spans(star):
    return {s: (lc.time.value.min(), lc.time.value.max())
            for s, lc in zip(star["search_sectors"], star["search"])}


# ------------------------------------------------------------------- V1 to V3

def v1(star, r, ctx):
    ra, dec, P = float(star["meta"]["RA_OBJ"]), float(star["meta"]["DEC_OBJ"]), r["period"]
    hits = []
    for name, cra, cdec, cper in ctx["ebs"]:
        idx, sep = near(ra, dec, cra, cdec, PIX2)
        for i, s in zip(idx, sep):
            pe = float(np.asarray(cper)[i])
            match = bool(np.isfinite(pe) and pe > 0 and
                         lib.period_match(P, pe, tol=0.01, factors=(1, 2, 0.5)) is not None)
            hits.append({"cat": name, "sep": round(float(s), 1), "period": pe, "match": match})
    if any(h["match"] for h in hits):
        return "fail", "catalogued EB within 42\" at the signal period", hits
    if hits:
        return "flag", "catalogued EB within 42\" without a period match", hits
    return "pass", None, hits


def v2_v3(star, r, ctx):
    ra, dec = float(star["meta"]["RA_OBJ"]), float(star["meta"]["DEC_OBJ"])
    g = gaia_cone(star["tic"], ra, dec)
    dt = 16.0
    gra = g["ra"] - g["pmra"].fillna(0) * dt / 3.6e6 / np.cos(np.radians(g["dec"]))
    gdec = g["dec"] - g["pmdec"].fillna(0) * dt / 3.6e6
    g = g.assign(gra=gra, gdec=gdec).sort_values("gdec").reset_index(drop=True)
    idx, sep = near(ra, dec, g["gra"].to_numpy(), g["gdec"].to_numpy(), CONE * 3600)
    flux = 10 ** (-0.4 * g["phot_g_mean_mag"].values[idx])
    ok = np.isfinite(flux)
    idx, sep, flux = idx[ok], sep[ok], flux[ok]
    target = int(np.argmin(sep)) if len(sep) and sep.min() <= 2.0 else None
    f_tot = flux[sep <= PIX2].sum()
    could = []
    for k in range(len(idx)):
        if k == target:
            continue
        need = r["depth"] * f_tot / flux[k]
        if need <= 1.0:
            could.append({"sep": round(float(sep[k]), 1), "need": round(float(need), 4)})
    cen = r.get("centroid_sigma")
    if any(c["sep"] <= PIX2 for c in could) and cen is not None and cen >= 3:
        v2 = ("fail", "neighbour within 42\" could make the dip, centroid shift 3 sigma or more")
    elif could:
        v2 = ("flag", f"{len(could)} neighbour(s) could make the dip")
    else:
        v2 = ("pass", None)
    if target is None:
        v3 = ("n/a", "no Gaia source within 2\"")
    else:
        ruwe = g["ruwe"].values[idx[target]]
        v3 = ("flag", f"RUWE {ruwe:.2f}") if np.isfinite(ruwe) and ruwe > 1.4 else ("pass", None)
    return v2, v3, {"n_gaia": int(len(idx)), "could": could}


# ------------------------------------------------------------------- V7

def qlp_lcs(tic, sectors):
    """QLP light curves of the given sectors, the highest version of each."""
    sr = lib.with_time_limit(lk.search_lightcurve, f"TIC {tic}", mission="TESS", author="QLP")
    best = {}
    for i in range(len(sr)):
        s = int(sr.table["mission"][i].split()[-1])
        if s not in sectors:
            continue
        fn = str(sr.table["productFilename"][i])
        v = int(m.group(1)) if (m := re.search(r"_v(\d+)_", fn)) else 0
        if s not in best or v > best[s][0]:
            best[s] = (v, i)
    out = {}
    for s, (_, i) in sorted(best.items()):
        lc = lib.with_time_limit(sr[i].download, download_dir=QLP_DIR, quality_bitmask="default")
        out[s] = lib.mask_orbit_edges(lib.clean(lc))
    return out


def v7(star, r, inject=None):
    P, t0, dur = r["period"], r["t0"], r["duration"]
    lcs = qlp_lcs(star["tic"], set(star["search_sectors"]))
    if not lcs:
        return "flag", "QLP untestable: no QLP light curve", {}
    if inject is not None:
        for lc in lcs.values():
            lc.flux = lc.flux * inject(lc.time.value)
    t, f = masked_flat(lib.stitch(list(lcs.values())), P, t0, dur)
    n_tr, dq, eq = snr_at(t, f, P, t0, dur)
    info = {"qlp_sectors": sorted(lcs), "qlp_transits": n_tr}
    if n_tr == 0 or not np.isfinite(eq) or eq <= 0:
        return "flag", "QLP untestable: no full transit", info
    exp = r["depth"] / eq
    diff = abs(dq - r["depth"]) / np.sqrt(eq ** 2 + r["depth_err"] ** 2 + (0.05 * r["depth"]) ** 2)
    info.update({"qlp_expected_snr": float(exp), "qlp_snr": float(dq / eq),
                 "qlp_diff_sigma": float(diff)})
    if exp < 7:
        return "flag", "QLP untestable: expected SNR under 7", info
    if dq / eq < 3:
        return "fail", "QLP does not show the dip", info
    if diff >= 3:
        return "fail", "QLP depth differs by 3 sigma or more", info
    return "pass", None, info


# ------------------------------------------------------------------- V9 and V10

def ffi_tces(tic, ctx):
    """Periods of the star's SPOC FFI TCEs, from the DV results files (path by the naming
    pattern, which also covers the files sector 59's script omits)."""
    out = []
    tid = f"{tic:016d}"
    for run in ctx["dv_run"][rows_of(ctx["dv_tic"], tic)]:
        run = str(run)
        span = run if "-" in run else f"{run}-{run}"  # single sectors are named s0070-s0070
        uri = (f"mast:HLSP/tess-spoc/{run}/target/{tid[0:4]}/{tid[4:8]}/{tid[8:12]}/"
               f"{tid[12:16]}/hlsp_tess-spoc_tess_phot_{tid}-{span}_tess_v1_dvr.xml")
        path = os.path.join(DV_DIR, os.path.basename(uri))
        if not os.path.exists(path):
            os.makedirs(DV_DIR, exist_ok=True)

            def fetch():
                urllib.request.urlretrieve(MAST_FILE + uri, path + ".tmp")
                os.replace(path + ".tmp", path)
            try:
                lib.with_time_limit(fetch)
            except Exception:
                out.append({"run": run, "period": np.nan, "mes": np.nan})
                continue
        for el in ET.parse(path).getroot().iter():
            if el.tag.endswith("planetCandidate") and el.get("orbitalPeriodInDays"):
                out.append({"run": run, "period": float(el.get("orbitalPeriodInDays")),
                            "mes": float(el.get("maxMultipleEventSigma", "nan"))})
    return out


def v9_v10(star, r, ctx, all_sectors, inject=None):
    tic, P, t0, dur = star["tic"], r["period"], r["t0"], r["duration"]
    has_toi = bool(len(ctx["toi_tic"][rows_of(ctx["toi_tic"], tic)]))
    facs = (1, 2, 3, 0.5, 1 / 3)
    sl = rows_of(ctx["tce_tic"], tic)
    tces = [{"kind": "2-minute", "period": float(p), "last": int(s_)}
            for p, s_ in zip(ctx["tce_per"][sl], ctx["tce_last"][sl])]
    tces += [{"kind": "FFI", **x} for x in ffi_tces(tic, ctx)]
    unknown = [x for x in tces if not np.isfinite(x["period"])]
    tces = [x for x in tces if np.isfinite(x["period"])]
    match = [x for x in tces if lib.period_match(P, x["period"], tol=0.01, factors=facs) is not None]
    info = {"n_tce": len(tces), "n_tce_period_unknown": len(unknown)}
    # single-sector SNR of every search sector (V9 rule 2a, V10)
    flat_t = np.asarray(r["_flat"].time.value, float)
    flat_f = lib.vals(r["_flat"].flux)
    per = {}
    for s, (a, b) in sector_spans(star).items():
        m = (flat_t >= a) & (flat_t <= b)
        n_tr, d, e = snr_at(flat_t[m], flat_f[m], P, t0, dur)
        per[s] = (n_tr, d / e if n_tr and np.isfinite(e) and e > 0 else np.nan)
    info["sector_snr"] = {int(s): [n, None if not np.isfinite(x) else round(float(x), 2)]
                          for s, (n, x) in per.items()}
    v10 = ("pass", None)
    if (float(star["meta"].get("TESSMAG") or 99) < 13.5 and not has_toi and
            any(56 <= s <= 86 and np.isfinite(x) and x >= TPS for s, (_, x) in per.items())):
        v10 = ("flag", "no TOI though QLP searched this star")
    if match:
        if has_toi:
            return ("pass", "TCE match on a TOI star", info), v10
        two = [x for x in match if x["kind"] == "2-minute"]
        if any(ctx["sector_end"].get(x["last"], pd.Timestamp.max) <= REVIEWED_BY for x in two):
            return ("fail", "matches a SPOC TCE, not promoted to TOI", info), v10
        why = "TCE not yet reviewed" + ("" if two else " (FFI TCE, review not documented)")
        return ("flag", why, info), v10
    if unknown:  # rule 2 needs "no TCE of the star matches", which cannot be shown here
        return ("flag", "TCE period unknown (DV results file missing)", info), v10
    hours = dur * 24
    if 2 <= hours <= 15:
        for s, (n_tr, x) in per.items():
            if 36 <= s <= 86 and n_tr >= 2 and np.isfinite(x) and x >= TPS:
                return ("fail", f"no SPOC TCE, though SNR in sector {s} is {x:.1f}", info), v10
        # rule 2b: sectors 56 to 69 together, hold-out left out
        grp = [s for s in all_sectors if 56 <= s <= 69 and s != star["holdout_sector"]]
        if len(grp) >= 2:
            ts, fs = [], []
            spans = sector_spans(star)
            for s in grp:
                if s in spans:
                    m = (flat_t >= spans[s][0]) & (flat_t <= spans[s][1])
                    ts.append(flat_t[m])
                    fs.append(flat_f[m])
                else:
                    lc = ffi.read(ffi.download(tic, s))
                    if inject is not None:
                        lc.flux = lc.flux * inject(lc.time.value)
                    a, b = masked_flat(lc, P, t0, dur)
                    ts.append(a)
                    fs.append(b)
            n_tr, d, e = snr_at(np.concatenate(ts), np.concatenate(fs), P, t0, dur)
            x = d / e if n_tr and np.isfinite(e) and e > 0 else np.nan
            info["snr_56_69"] = [n_tr, None if not np.isfinite(x) else round(float(x), 2)]
            if n_tr >= 2 and np.isfinite(x) and x >= TPS:
                return ("fail", f"no SPOC TCE, though SNR in sectors 56 to 69 is {x:.1f}", info), v10
    return ("pass", None, info), v10


# ------------------------------------------------------------------- all tests

def duplicate(star, r, ctx):
    ra, dec = float(star["meta"]["RA_OBJ"]), float(star["meta"]["DEC_OBJ"])
    idx, _ = near(ra, dec, ctx["known_ra"], ctx["known_dec"], PIX2)
    idx = np.union1d(idx, np.flatnonzero(ctx["known_tic"] == star["tic"]))
    facs = (1, 2, 3, 4, 5, 0.5, 1 / 3, 0.25, 0.2)
    for i in idx:
        p = float(ctx["known_per"][i])
        if np.isfinite(p) and p > 0 and lib.period_match(r["period"], p, tol=0.01,
                                                         factors=facs) is not None:
            return str(ctx["known_what"][i])
    return None


def vet(star, r, ctx, all_sectors, skip=(), inject=None):
    """Every test, in order. `skip` names tests left out, like ("V1",) for set EB or ("V9",) for
    injections. Returns fails, flags, the status of each test, and the automatic candidate points."""
    tests, fails, flags, extra = {}, [], [], {}

    def put(name, res):
        status, why = res[0], res[1]
        tests[name] = status
        if status == "fail":
            fails.append(f"{name} {why}")
        elif status == "flag":
            flags.append(f"{name} {why}")

    if "V1" not in skip:
        res = v1(star, r, ctx)
        put("V1", res)
        extra["V1"] = res[2]
    v2, v3, extra["V2"] = v2_v3(star, r, ctx)
    put("V2", v2)
    put("V3", v3)
    frozen_fails, frozen_flags = lib.vetting_verdict(r)  # V4, V5, V6, V8, radius, frozen flags
    fails += frozen_fails
    flags += frozen_flags
    if "V7" not in skip:
        res = v7(star, r, inject=inject)
        put("V7", res)
        extra["V7"] = res[2]
    if "V9" not in skip:
        v9, v10 = v9_v10(star, r, ctx, all_sectors, inject=inject)
        put("V9", v9)
        put("V10", v10)
        extra["V9"] = v9[2]
    dup = duplicate(star, r, ctx)
    auto = (not r["detection_fails"] and r.get("prediction") == "pass" and not fails
            and dup is None)
    return {"fails": fails, "flags": flags, "tests": tests, "duplicate": dup,
            "auto_candidate": auto, "detail": extra}
