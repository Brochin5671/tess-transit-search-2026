"""Vetting for v2 (RULES_V2.md, "Vetting"). Every test runs, in the order of the rules table.

Each test returns {"result": "pass" | "flag" | "fail" | "UNAVAILABLE" | "NO DATA", ...}.
NO DATA counts as a flag. A network failure gives UNAVAILABLE, never a crash.
"""
import io
import os
import zipfile
from math import gcd

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy import ndimage, stats
from scipy.special import erfcinv

import lc as L
import net
from lc import v1

import catalogs as v1cat  # noqa: E402  (frozen v1: vsx_is_eb)
import vet as v1vet  # noqa: E402  (frozen v1: qlp_lcs, v9_v10, context)

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_DATA = "https://gea.esac.esa.int/data-server/data"
R_V1 = 42.0  # arcsec
R_B2 = 600.0  # arcsec (10 arcmin)
R_B3 = 150.0  # arcsec (2.5 arcmin)
R_SELF = 2.0  # arcsec: an entry this close to the target is the target's own (B2)
RATIOS = [(1, 1), (2, 1), (1, 2), (3, 1), (1, 3), (3, 2), (2, 3)]  # B2, P_A / P_B = p / q
SIG_P_MIN, SIG_T_MIN = 3.5, 2.0  # Coughlin et al. 2014, criterion 3
M_JUP_KG, M_SUN_KG, G_SI = 1.89813e27, 1.98847e30, 6.674e-11
NSS_TABLES = ("nss_two_body_orbit", "nss_acceleration_astro", "nss_non_linear_spectro",
              "nss_multiple_orbits")


def propagate(ra, dec, pmra, pmdec, dt_yr):
    """Move a position by its proper motion (mas/yr) over dt_yr years (small-angle, enough
    within a few arcmin and decades)."""
    pmra = 0.0 if pmra is None or not np.isfinite(pmra) else float(pmra)
    pmdec = 0.0 if pmdec is None or not np.isfinite(pmdec) else float(pmdec)
    return (ra + pmra * dt_yr / 3.6e6 / np.cos(np.radians(dec)), dec + pmdec * dt_yr / 3.6e6)


TIC_EPOCH, DR3_EPOCH, DR4_EPOCH = 2000.0, 2016.0, 2017.5


def btjd_year(t):
    return 2000.0 + (float(t) + 2457000.0 - 2451545.0) / 365.25


def res(result, **kw):
    return {"result": result, **kw}


SIMBAD_CAP_S = 60  # total SIMBAD wait for one star, every mirror and retry
SIMBAD_MIRROR_S = SIMBAD_CAP_S // 3  # each of the 3 mirrors gets a share, so a hung one cannot use the
#                                      whole cap before the next is tried
SIMBAD_CHECK_QUERY = "SELECT TOP 1 main_id FROM basic"


class SimbadDown(net.Unavailable):
    """SIMBAD did not answer: in the block's outage check, earlier in this run, or within the cap."""

    def __init__(self, cause, detail):
        super().__init__(detail)
        self.cause = cause


def _simbad(query, use_cache=True):
    return net.fetch("simbad", "simbad/sim-tap/sync", use_cache=use_cache, wall=SIMBAD_MIRROR_S, data={
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query})


def _mark_down(flag):
    if flag:
        open(flag, "a").close()


def simbad_check(flag):
    """The block's one outage check: a small query, not cached, under the cap. When it
    fails, the flag file tells every worker not to query SIMBAD in this run."""
    import time as _t
    t0 = _t.time()
    try:
        with net.wall_limit(SIMBAD_CAP_S, net.CapReached):
            _simbad(SIMBAD_CHECK_QUERY, use_cache=False)
        return {"ok": True, "wall_s": round(_t.time() - t0, 1)}
    except (net.Unavailable, net.CapReached) as e:
        _mark_down(flag)
        return {"ok": False, "wall_s": round(_t.time() - t0, 1), "detail": f"{type(e).__name__}: {e}"[:300]}


def simbad_cone(ra, dec, flag=None):
    """SIMBAD objects within 42 arcsec, only while SIMBAD answers in this run, with a total wait of
    SIMBAD_CAP_S over every mirror and retry. A failure sets the run's flag."""
    if flag and os.path.exists(flag):
        raise SimbadDown("SIMBAD down", "SIMBAD did not answer earlier in this run")
    try:
        with net.wall_limit(SIMBAD_CAP_S, net.CapReached):
            return _simbad(f"SELECT main_id, otype, ra, dec FROM basic WHERE 1 = CONTAINS(POINT('ICRS', "
                           f"ra, dec), CIRCLE('ICRS', {ra}, {dec}, {R_V1 / 3600}))")
    except net.CapReached:
        _mark_down(flag)
        raise SimbadDown("SIMBAD wait cap", f"no answer within {SIMBAD_CAP_S} s over every mirror")
    except net.Unavailable as e:
        _mark_down(flag)
        raise SimbadDown("SIMBAD down", str(e)[:300])


# ------------------------------------------------------------------- queries

def gaia_tap(adql, service="gaia"):
    """CSV reply of one ESA Gaia TAP query, cached."""
    body = net.fetch(service, GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL",
                                               "FORMAT": "csv", "QUERY": adql}, mirrors=[None])
    from cats import ID_DTYPE  # Gaia IDs read as text
    return pd.read_csv(io.BytesIO(body), dtype=ID_DTYPE)


def num(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else np.nan
    except (TypeError, ValueError):
        return np.nan


def gaia_cone(ra, dec):
    """Gaia DR3 sources within 2.5 arcmin (B3, V3, target match)."""
    return gaia_tap(
        "SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, phot_g_mean_flux, ruwe, "
        "DISTANCE(POINT(ra, dec), POINT({0}, {1})) * 3600 AS sep "
        "FROM gaiadr3.gaia_source WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({0}, {1}, {2}))"
        .format(ra, dec, R_B3 / 3600))


def target_gaia(cone):
    """The Gaia DR3 source matched to the target: the nearest within 2 arcsec."""
    c = cone[cone["sep"] <= 2.0].sort_values("sep")
    return None if c.empty else c.iloc[0]


# ------------------------------------------------------------------- RV and NSS

RV_CONTROL_P = np.geomspace(0.5, 30.0, 20)  # RULES_V2.md change 4: fixed control periods, d
RV_ALIAS_TOL = 0.01  # a control period within 1% of P, 2P or P/2 is left out


def rv_fit(t, y, w, P, t0):
    """Weighted fit of gamma - K sin(2 pi (t - t0) / P), transit at t0 (circular orbit).
    Returns K, its error and the chi-square drop over a constant."""
    A = np.vstack([np.ones_like(t), -np.sin(2 * np.pi * (t - t0) / P)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    gamma, K = cov @ (A.T @ (w * y))
    chi1 = float(np.sum(w * (y - A @ np.array([gamma, K])) ** 2))
    chi0 = float(np.sum(w * (y - np.sum(w * y) / w.sum()) ** 2))
    return float(K), float(np.sqrt(cov[1, 1])), max(chi0 - chi1, 0.0)


def rv_controls(P):
    """The control periods left after the signal period and its 2x and 1/2 aliases are left out."""
    return [c for c in RV_CONTROL_P if all(abs(c - a) / a > RV_ALIAS_TOL for a in (P, 2 * P, P / 2))]


def rv_compute(d, sig, mass, ruwe=None):
    """RV test from a DataFrame of DR4 epoch velocities (EPOCH_PARAMETERS_RVS_SINGLE).
    Change 4: a fail also needs K at the signal period to stand out from the K fitted at the
    control periods, larger than |K| at all but one of them. Where K meets the old fail test but
    does not stand out, and any control K is at 3 sigma, the result is the flag "uninformative",
    with RUWE beside it."""
    if d is None or d.empty or "obs_time_rv" not in d:
        return res(net.NO_DATA, detail="no DR4 epoch radial velocities")
    d = d[d["rv_validity_flag"].astype(str).str.lower() == "true"]
    if len(d) < 3:
        return res(net.NO_DATA, detail=f"{len(d)} valid epochs")
    t = Time(d["obs_time_rv"].to_numpy(float) + 2455197.5, format="jd", scale="tcb").tdb.jd - 2457000.0
    y, s_ = d["radial_velocity"].to_numpy(float), d["radial_velocity_error"].to_numpy(float)
    w = 1 / s_ ** 2
    K, sK, dchi = rv_fit(t, y, w, sig["period"], sig["t0"])
    p = float(stats.chi2.sf(dchi, 1))
    M = mass or 0.5
    k13 = (2 * np.pi * G_SI / (sig["period"] * 86400)) ** (1 / 3) * 13 * M_JUP_KG / (M * M_SUN_KG) ** (2 / 3) / 1000
    ctrl = [(P, *rv_fit(t, y, w, P, sig["t0"])[:2]) for P in rv_controls(sig["period"])]
    n_beaten = sum(K > abs(k) for _, k, _ in ctrl)
    n_ctrl_3sig = sum(abs(k) >= 3 * e for _, k, e in ctrl)
    stands_out = K >= 3 * sK and n_beaten >= len(ctrl) - 1
    out = dict(n_epochs=int(len(y)), K_kms=float(K), K_err_kms=sK, p=p, K13_kms=float(k13),
               n_controls=len(ctrl), n_controls_beaten=int(n_beaten), n_controls_3sigma=int(n_ctrl_3sig),
               stands_out=bool(stands_out), ruwe=None if ruwe is None else float(ruwe),
               controls=[{"P": float(c), "K_kms": k, "K_err_kms": e} for c, k, e in ctrl])
    if K - 3 * sK > k13 and p < 1e-3:
        if stands_out:
            return res("fail", **out, why="K above a 13 Jupiter mass companion at 3 sigma")
        if n_ctrl_3sig:
            return res("flag", **out, why="uninformative (the star varies at many periods)")
    if abs(K) >= 3 * sK:
        return res("flag", **out, why="K at 3 sigma")
    return res("pass", **out)


def nss_from(rows, sig):
    """NSS test from the target's rows in the four DR4 non-single-star tables."""
    found = []
    for tab, r in rows:
        P = num(r.get("period"))
        m = v1.period_match(sig["period"], P, tol=0.01) if np.isfinite(P) else None
        found.append({"table": tab, "solution_type": str(r.get("solution_type")), "period": P,
                      "significance": num(r.get("significance")), "period_matches_transit": m})
    return res("flag", solutions=found) if found else res("pass")


def batch_dr4_ids(targets):
    """DR4 source of each target {key: (dr3_id, ra, dec, pmra, pmdec)}: the same source_id in
    gaiadr4.gaia_source (one uploaded ID join), else the nearest DR4 source within 2 arcsec of
    the DR3 position moved to 2017.5 (one cone each)."""
    import cats
    ids = sorted({int(v[0]) for v in targets.values() if v[0] is not None})
    same = set()
    if ids:
        d = cats.tap_async("SELECT u.sid, g.source_id FROM tap_upload.t AS u "
                           "JOIN gaiadr4.gaia_source AS g ON g.source_id = u.sid", upload_ids=ids)
        same = set(d["source_id"].astype("int64"))
    out = {}
    for k, (sid, ra, dec, pmra, pmdec) in targets.items():
        if sid is not None and int(sid) in same:
            out[k] = (int(sid), "same source_id")
            continue
        r4, d4 = propagate(ra, dec, pmra, pmdec, DR4_EPOCH - DR3_EPOCH)
        d = gaia_tap("SELECT source_id, DISTANCE(POINT(ra, dec), POINT({0}, {1})) * 3600 AS sep "
                     "FROM gaiadr4.gaia_source WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({0}, {1}, {2})) "
                     "ORDER BY sep".format(r4, d4, 2.0 / 3600))
        out[k] = (int(d.iloc[0]["source_id"]), f"nearest within 2 arcsec at 2017.5, {d.iloc[0]['sep']:.2f} arcsec") \
            if not d.empty else (None, "no DR4 source within 2 arcsec at 2017.5")
    return out


def nss_sorted(d):
    """NSS rows sorted by source_id and solution_id, then by the whole row, so the order of the
    archive's reply cannot change a record. Two rows of one source can share a
    solution_id (an SB1 and an EclipsingBinary solution), hence the last key."""
    if d.empty:
        return d
    key = d.astype(str).agg("|".join, axis=1)
    return (d.assign(_row=key).sort_values(["source_id", "solution_id", "_row"], kind="stable")
            .drop(columns="_row").reset_index(drop=True))


def batch_nss(dr4_ids):
    """Rows of the four DR4 non-single-star tables for the uploaded DR4 IDs (one job each)."""
    import cats
    ids = sorted({int(i) for i in dr4_ids if i is not None})
    rows = {}
    if not ids:
        return rows
    for tab in NSS_TABLES:
        d = cats.tap_async(f"SELECT n.* FROM tap_upload.t AS u JOIN gaiadr4.{tab} AS n "
                           f"ON n.source_id = u.sid", upload_ids=ids)
        d = nss_sorted(d)
        for _, r in d.iterrows():
            rows.setdefault(int(r["source_id"]), []).append((tab, r))
    return rows


class RVReplies(dict):
    """Epoch tables by DR4 source_id. `rows` counts the epoch rows of each source in the replies,
    from the source_id column of every CSV, apart from the split."""

    def __init__(self):
        super().__init__()
        self.rows = {}


def rv_reply_sources(body):
    """Epoch rows of each source_id in one DataLink reply, read from every CSV in it."""
    n = {}
    with zipfile.ZipFile(io.BytesIO(body)) as z:
        for name in z.namelist():
            if name.endswith(".csv"):
                for sid in pd.read_csv(z.open(name), usecols=["source_id"], dtype=str)["source_id"]:
                    n[int(sid)] = n.get(int(sid), 0) + 1
    return n


def read_rv_reply(body):
    """Epoch table of each source in one DataLink reply. A reply for one source names it
    in its file; a reply for more than one holds a single CSV with a source_id column. Every CSV
    is read and split by source_id, whatever its name."""
    out = {}
    with zipfile.ZipFile(io.BytesIO(body)) as z:
        for name in z.namelist():
            if name.endswith(".csv"):
                from cats import ID_DTYPE  # Gaia IDs read as text
                d = pd.read_csv(z.open(name), dtype=ID_DTYPE)
                for sid, g in d.groupby("source_id", sort=True):
                    out[int(sid)] = g.reset_index(drop=True)
    return out


DATALINK_CHUNK = 10  # DR4 IDs per DataLink request
DATALINK_S = 180  # read timeout and wall limit of one DataLink request, seconds


def batch_rv(dr4_ids, chunk=DATALINK_CHUNK):
    """DR4 epoch radial velocities for many sources: one DataLink request for each chunk of IDs.
    The reply holds one file for each source that has epochs. Each request may take DATALINK_S,
    and all of them together DATALINK_S times the number of requests."""
    ids = sorted({int(i) for i in dr4_ids if i is not None})
    out = RVReplies()
    n_req = -(-len(ids) // chunk)
    with net.wall_limit(DATALINK_S * max(n_req, 1), net.Unavailable):
        for k in range(0, len(ids), chunk):
            part = ids[k:k + chunk]
            body = net.fetch("gaia", GAIA_DATA, mirrors=[None], data={
                "ID": ",".join(map(str, part)), "RELEASE": "Gaia DR4",
                "RETRIEVAL_TYPE": "EPOCH_PARAMETERS_RVS_SINGLE", "DATA_STRUCTURE": "DATAMODEL_GAIA",
                "FORMAT": "csv", "VALID_DATA": "false", "USE_ZIP_ALWAYS": "true"}, ok_status=(200, 204),
                timeout=(net.TIMEOUT[0], DATALINK_S), wall=DATALINK_S)
            if not body:
                continue
            try:
                for sid, k_ in rv_reply_sources(body).items():
                    out.rows[sid] = out.rows.get(sid, 0) + k_
                out.update(read_rv_reply(body))
            except zipfile.BadZipFile:
                continue
    return out


# ------------------------------------------------------------------- catalogues

def catalogue_objects(ra, dec, cats):
    """Every EB and periodic variable within 10 arcmin, from the local copies of the V1 and B2
    catalogues (code/cats.py). Epochs are left in each catalogue's own system; `full_jd` turns
    them into full JDs."""
    objs = []

    def add(cat, name, r, P, T0, eb, src=None, tic=None):
        objs.append({"cat": cat, "name": str(name), "sep": float(r["sep"]), "P": P, "T0": T0,
                     "eb": bool(eb), "gaia": None if src is None or str(src) in ("nan", "") else str(src),
                     "tic": None if tic is None or str(tic) in ("nan", "") else int(float(tic)),
                     "ra": float(r["_ra"]), "dec": float(r["_dec"]), "type": r.get("Type")})
    for _, r in cats["vsx"].cone(ra, dec, R_B2).iterrows():
        add("VSX", r.get("Name"), r, num(r.get("Period")), num(r.get("Epoch")),
            v1cat.vsx_is_eb(str(r.get("Type", ""))))
    for _, r in cats["gaia_dr3_veb"].cone(ra, dec, R_B2).iterrows():
        f = num(r.get("Freq"))
        P = 1 / f if np.isfinite(f) and f > 0 else np.nan
        add("Gaia DR3 vari_eclipsing_binary", f"Gaia DR3 {r.get('Source')}", r, P,
            num(r.get("TimeRef")) + 2455197.5 + num(r.get("PhaseE1")) * P, True, r.get("Source"))
    for _, r in cats["gaia_dr4_veb"].cone(ra, dec, R_B2).iterrows():
        f = num(r.get("frequency"))
        P = 1 / f if np.isfinite(f) and f > 0 else np.nan
        add("Gaia DR4 vari_eclipsing_binary", f"Gaia DR4 {r.get('source_id')}", r, P,
            num(r.get("reference_time")) + 2455197.5 + num(r.get("derived_primary_ecl_phase")) * P,
            True, r.get("source_id"))
        if r.get("pos_source") == "all_source_astrometry":
            # position from gaiadr4.all_source_astrometry: a match is a flag only, since the
            # meaning of quality flag 8 is not verified
            objs[-1]["flag_only"] = True
            objs[-1]["source_flags"] = {k: r.get(k) for k in ("pos_source", "quality_flag", "spurious_class",
                                                               "unreliable_astrometry", "in_gaia_source")}
    for _, r in cats["tess_ebs"].cone(ra, dec, R_B2).iterrows():
        add("TESS EB", f"TIC {r.get('tess_id')}", r, num(r.get("period")), num(r.get("bjd0")), True,
            tic=r.get("tess_id"))
    for _, r in cats["ztf_chen2020"].cone(ra, dec, R_B2).iterrows():
        add("ZTF (Chen et al. 2020)", r.get("ID"), r, num(r.get("Per")),
            num(r.get("T0")) + 2400000.5, str(r.get("Type", "")).startswith("E"))
    for _, r in cats["asassn_catv2021"].cone(ra, dec, R_B2).iterrows():
        add("ASAS-SN", "ASASSN-V " + str(r.get("ASASSN-V")), r, num(r.get("Per")), num(r.get("HJD")),
            str(r.get("Type", "")).startswith("E"), r.get("GaiaDR3"))
    return objs


def v1_test(sig, star, ctx):
    """V1: EB catalogue entries within 42 arcsec at the signal period, or 2 or 1/2 of it."""
    hits = []
    for o in ctx["objs"]:
        if not o["eb"] or not np.isfinite(o["sep"]) or o["sep"] > R_V1 or not np.isfinite(o["P"]):
            continue
        k = v1.period_match(sig["period"], o["P"], tol=0.01, factors=(1, 2, 0.5))
        hits.append({**{x: o[x] for x in ("cat", "name", "sep", "P")}, "factor": k,
                     **({"flag_only": True, "source_flags": o["source_flags"]} if o.get("flag_only") else {})})
    matches = [h for h in hits if h["factor"] is not None and not h.get("flag_only")]
    if not hits:
        return res("pass")
    support = []
    if ctx["v4"] == "fail":
        support.append("V4 fails")
    if ctx["v5"] == "fail":
        support.append("V5 fails")
    for h in matches:
        if phase_half_differs(sig, h["P"]):
            support.append(f"phase 0.5 dip of a different depth at {h['P']:.5f} d")
    if matches and support:
        return res("fail", entries=hits, support=support)
    return res("flag", entries=hits)


def phase_half_differs(sig, Pc):
    """A dip at phase 0.5 of the catalogue period, of a different depth from phase 0, at 3 sigma."""
    flat = sig["_flat"]
    t, f = np.asarray(flat.time.value, float), v1.vals(flat.flux)
    dur = sig["duration"]
    oot = ~v1.in_transit(t, Pc, sig["t0"], dur, 3.0) & ~v1.in_transit(t, Pc, sig["t0"] + Pc / 2, dur, 3.0)
    sw, sr, _ = v1.noise_model(t, f, oot, dur)
    d = []
    for off in (0.0, 0.5):
        m = v1.in_transit(t, Pc, sig["t0"] + off * Pc, dur)
        n_tr = len(np.unique(v1.epoch_index(t[m], Pc, sig["t0"] + off * Pc)))
        if m.sum() < 3:
            return False
        d.append((1 - np.mean(f[m]), v1.depth_err(sw, sr, m.sum(), n_tr)))
    (d0, e0), (d5, e5) = d
    return bool(d5 / e5 >= 3 and abs(d0 - d5) / np.hypot(e0, e5) >= 3)


def sigma_of(x):
    return float(np.sqrt(2.0) * erfcinv(x)) if x > 0 else float("inf")


def coughlin(PA, TA, PB, TB):
    """Coughlin et al. 2014 ephemeris match, at the ratios of RULES_V2.md line 137 only."""
    for p, q in RATIOS:
        g = gcd(p, q)
        p, q = p // g, q // g
        dP = abs(q * PA - p * PB) / min(PA, PB)
        x = (TA - TB) / (PA / p) if np.isfinite(TB) else np.nan
        dT = abs(x - np.rint(x)) if np.isfinite(x) else np.nan
        sP = sigma_of(dP) if dP < 1 else 0.0
        sT = sigma_of(dT) if np.isfinite(dT) else None
        if sP >= SIG_P_MIN and sT is not None and sT >= SIG_T_MIN:
            return f"{p}/{q}"
    return None


def full_jd(T):
    """A catalogue epoch as a full JD: BTJD below 1e4, MJD below 1e5, else already full."""
    if not np.isfinite(T):
        return np.nan
    return T + 2457000.0 if T < 1e4 else T + 2400000.5 if T < 1e5 else T


# Position epochs of the B2 catalogues, for the own-entry test by position. None: the catalogue
# states no epoch (the VSX and ASAS-SN ReadMe files give J2000 as the equinox only, and the ZTF
# ReadMe could not be read on 2026-12-19), so the target is moved along its path over OWN_SPAN.
POS_EPOCH = {"TESS EB": TIC_EPOCH, "FP TOI": TIC_EPOCH, "Gaia DR3 vari_eclipsing_binary": DR3_EPOCH,
             "Gaia DR4 vari_eclipsing_binary": DR4_EPOCH, "VSX": None, "ZTF (Chen et al. 2020)": None,
             "ASAS-SN": None}
OWN_SPAN = (2000.0, 2025.0)  # ZTF positions are from its survey years
DR3_ID_CATS = {"Gaia DR3 vari_eclipsing_binary", "ASAS-SN"}  # their Gaia IDs are DR3 IDs


def own_entry(o, star, ctx):
    """B2: how an entry is the target's own ("TIC ID", "Gaia DR3 ID", "position at its epoch" or
    "position over the span"), or None. By TIC ID where it has one, then by Gaia DR3 ID, and only
    then by position: within R_SELF of the target moved to the entry's epoch, or at any time in
    OWN_SPAN when the catalogue states no epoch."""
    if o.get("tic") is not None and o["tic"] >= 0:
        return "TIC ID" if int(o["tic"]) == int(star["tic"]) else None
    if o.get("gaia") is not None:
        if str(o["gaia"]) in ctx["target_gaia_ids"]:
            return "Gaia DR3 ID"
        if o.get("cat") in DR3_ID_CATS:
            return None  # a different Gaia DR3 source
    if not (np.isfinite(o.get("ra", np.nan)) and np.isfinite(o.get("dec", np.nan))):
        return None
    tg = ctx["target_row"]
    pm = (num(tg["pmra"]), num(tg["pmdec"])) if tg is not None else \
        (num(star["meta"].get("PMRA")), num(star["meta"].get("PMDEC")))
    ra0, de0 = ctx["target_radec"]  # epoch 2016
    ep = POS_EPOCH.get(o.get("cat"))
    years = [ep] if ep is not None else np.linspace(*OWN_SPAN, 81)
    cosd = np.cos(np.radians(de0))
    for y in years:
        ra, de = propagate(ra0, de0, *pm, y - DR3_EPOCH)
        if np.hypot((o["ra"] - ra) * cosd, o["dec"] - de) * 3600 <= R_SELF:
            return "position at its epoch" if ep is not None else "position over the span"
    return None


def b2(sig, star, ctx):
    """B2: ephemeris match within 10 arcmin to other sources only (not the target's own)."""
    TA = sig["t0"] + 2457000.0
    hits = []
    cands = [o for o in ctx["objs"] if np.isfinite(o["P"]) and o["P"] > 0]
    cands += ctx.get("fp_tois", []) + ctx.get("other_signals", [])
    own = []
    for o in cands:
        how = own_entry(o, star, ctx)
        k = coughlin(sig["period"], TA, o["P"], full_jd(o["T0"]))
        if how:  # "ratio": the match it would have given as another source
            own.append({"cat": o.get("cat"), "name": o.get("name"), "how": how, "ratio": k})
            continue
        if k:
            hits.append({"cat": o["cat"], "name": o["name"], "sep": o["sep"], "P": o["P"], "ratio": k,
                         **({"flag_only": True, "source_flags": o["source_flags"]} if o.get("flag_only") else {})})
    # own entries are recorded, so a block can count those that only the span rule decides
    rec = {"own_entries": own, "own_by_span": sum(o["how"] == "position over the span" for o in own)}
    if any(not h.get("flag_only") for h in hits):
        return res("fail", matches=hits, **rec)
    if hits:
        return res("flag", matches=hits, why="match only to DR4 EBs placed by all_source_astrometry", **rec)
    return res("pass", **rec)


# ------------------------------------------------------------------- pixels

B1_FLOOR_ARCSEC = 3.4  # systematic floor per component (Bryson et al. 2013, sec. VI.3)

def b1_offsets(tpf, P, t0, dur, cube_scale=None):
    """Per-transit offsets of the difference-image centroid from the out-of-transit centroid of
    the same frames (Bryson et al. 2013, sec. III.3), in arcsec (east, north), from flux-weighted
    centroids over the SPOC aperture grown by one pixel. `cube_scale(t)` multiplies the cube
    (a transit injected into the pixels, for tests)."""
    t = np.asarray(tpf.time.value, float)
    cube = np.asarray(tpf.flux.value, float)
    if cube_scale is not None:
        cube = cube * cube_scale(t)[:, None, None]
    ap = ndimage.binary_dilation(tpf.pipeline_mask, structure=np.ones((3, 3), bool))
    yy, xx = np.indices(ap.shape)
    x = v1.phase_time(t, P, t0)
    ep = v1.epoch_index(t, P, t0)
    out = []

    def cen(img):
        w = np.where(ap & np.isfinite(img) & (img > 0), img, 0.0)
        return ((w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()) if w.sum() > 0 else None
    for e in np.unique(ep[np.abs(x) < 0.5 * dur]):
        m_in = (ep == e) & (np.abs(x) < 0.5 * dur)
        m_out = (ep == e) & (np.abs(x) > dur) & (np.abs(x) < 3 * dur)
        if m_in.sum() < 3 or m_out.sum() < 6:
            continue
        oot = np.nanmean(cube[m_out], 0)
        c_oot, c_diff = cen(oot), cen(oot - np.nanmean(cube[m_in], 0))
        if c_oot is None or c_diff is None:
            continue
        a = tpf.wcs.pixel_to_world(*c_oot)
        b = tpf.wcs.pixel_to_world(*c_diff)
        de = np.radians(a.dec.deg)
        out.append(((b.ra.deg - a.ra.deg) * np.cos(de) * 3600, (b.dec.deg - a.dec.deg) * 3600,
                    float(np.nanmedian(t[m_in]))))
    return out


def b1(sig, star, ctx, cube_scale=None):
    """B1: the transit source offset from the target, measured as the difference-image centroid
    minus the out-of-transit centroid of the same frames (Bryson et al. 2013), with a systematic
    floor in quadrature. The implied source position is the target, moved to the epoch of the
    frames, plus the offset. A neighbour within 1 sigma of it is implicated."""
    P, t0, dur = sig["period"], sig["t0"], sig["duration"]
    offs = []
    for s in star["search_sectors"]:
        try:
            tpf = L.lk.read(L.tpf_file(star["tic"], s), quality_bitmask="default")
        except net.Unavailable as e:  # a failed fetch is not "no pixel data"
            return res(net.UNAVAILABLE, cause="pixel file fetch", cause_class="retryable", sector=s,
                       detail=str(e)[:300])
        offs += b1_offsets(tpf, P, t0, dur, cube_scale)
    if len(offs) < 3:
        return res("flag", why="untestable: fewer than 3 transits with a difference image", n=len(offs))
    o = np.array(offs)
    mx, my = o[:, 0].mean(), o[:, 1].mean()
    floor = B1_FLOOR_ARCSEC or 0.0
    ex = float(np.hypot(o[:, 0].std(ddof=1) / np.sqrt(len(o)), floor))
    ey = float(np.hypot(o[:, 1].std(ddof=1) / np.sqrt(len(o)), floor))
    off = float(np.hypot(mx, my))
    err = float(np.hypot(mx * ex, my * ey) / off) if off > 0 else float(np.hypot(ex, ey))
    sigma = off / err if err > 0 else 0.0
    ep = btjd_year(np.mean(o[:, 2]))
    tg = ctx["target_row"]
    ra0, de0 = ctx["target_radec"]
    if tg is not None:
        ra0, de0 = propagate(ra0, de0, num(tg["pmra"]), num(tg["pmdec"]), ep - DR3_EPOCH)
    cosd = np.cos(np.radians(de0))
    near = []
    for _, r in ctx["cone"].iterrows():
        rn, dn = propagate(float(r["ra"]), float(r["dec"]), num(r["pmra"]), num(r["pmdec"]), ep - DR3_EPOCH)
        near.append((int(r["source_id"]), float(np.hypot((rn - ra0) * cosd * 3600 - mx, (dn - de0) * 3600 - my))))
    ctx["b1_centroid"] = {"dx": float(mx), "dy": float(my), "err": err, "sigma": float(sigma)}
    ctx["b1_dist"] = dict(near)
    out = dict(n=len(o), offset_arcsec=off, err_arcsec=err, sigma=float(sigma), floor_arcsec=floor,
               east=float(mx), north=float(my))
    implicated = [sid for sid, d in near if str(sid) not in ctx["target_gaia_ids"] and d <= err]
    if sigma >= 3 and implicated:
        return res("fail", **out, implicated=implicated)
    return res("pass", **out)


def b3(sig, star, ctx):
    """B3: neighbour flux budget within 2.5 arcmin. B1 rules a neighbour out when it lies more
    than 3 sigma from the difference centroid. RULES_V2.md change 14: a neighbour within 42" that
    could make the dip and that B1 does not rule out fails B3 only when B1 measured an offset of 3
    sigma or more (so the neighbour lies within 3 sigma of an offset centroid). Otherwise B1 cannot
    resolve it, and B3 is a flag, "possible blend", with each such neighbour's Gaia ID, separation
    and depth needed."""
    cone = ctx["cone"]
    within = cone[cone["sep"] <= R_V1]
    F_tot = float(np.nansum(within["phot_g_mean_flux"]))
    could = []
    for _, r in cone.iterrows():
        sid = str(int(r["source_id"]))
        if sid in ctx["target_gaia_ids"]:
            continue
        Fi = num(r["phot_g_mean_flux"])
        if not np.isfinite(Fi) or Fi <= 0:
            continue
        need = sig["depth"] * F_tot / Fi
        if need > 1:
            continue
        d = ctx.get("b1_dist", {}).get(int(sid))
        ruled_out = d is not None and ctx["b1_centroid"]["err"] > 0 and d > 3 * ctx["b1_centroid"]["err"]
        if not ruled_out:
            could.append({"gaia": sid, "sep": float(r["sep"]), "G": num(r["phot_g_mean_mag"]),
                          "depth_needed": float(need)})
    if any(c["sep"] <= R_V1 for c in could):
        b1c = ctx.get("b1_centroid")
        if b1c is not None and b1c.get("sigma", 0.0) >= 3:
            return res("fail", neighbours=could, b1_sigma=b1c["sigma"])
        return res("flag", why="possible blend", neighbours=could,
                   b1_sigma=None if b1c is None else b1c.get("sigma"))
    return res("flag", neighbours=could) if could else res("pass")


def v3(sig, star, ctx):
    tg = ctx["target_row"]
    if tg is None or not np.isfinite(num(tg["ruwe"])):
        return res(net.NO_DATA, detail="no Gaia DR3 match within 2 arcsec")
    return res("flag", ruwe=num(tg["ruwe"])) if num(tg["ruwe"]) > 1.4 else res("pass", ruwe=num(tg["ruwe"]))


# ------------------------------------------------------------------- light curve

def from_measure(sig):
    """V4, V5, V6, R1 to R4 from v1 `measure_signal` numbers, with v1's thresholds."""
    out = {}
    oe = sig.get("oddeven_sigma")
    out["V4"] = res("fail" if oe is not None and oe >= 3 else "pass", sigma=oe)
    ss = sig.get("sec_sigma")
    if ss is not None and ss >= 3:
        out["V5"] = res("fail" if sig["sec_depth"] >= 0.1 * sig["depth"] else "flag", sigma=ss,
                        share=float(sig["sec_depth"] / sig["depth"]) if sig["depth"] else None)
    else:
        out["V5"] = res("pass", sigma=ss)
    cs = sig.get("centroid_sigma")
    out["V6"] = res("flag" if cs is not None and cs >= 3 else "pass", sigma=cs)
    rp = sig.get("rp_rjup")
    out["R1"] = res("fail" if rp is not None and rp > 2.0 else "pass", rp_rjup=rp)
    rr = sig.get("rho_ratio")
    out["R2"] = res("flag" if rr is not None and not (0.2 <= rr <= 5) else "pass", ratio=rr)
    fr = (sig.get("fit") or {}).get("frac")
    out["R3"] = res("flag" if fr is not None and fr > 0.4 else "pass", ingress_share=fr)
    bk = sig.get("bkg_max_sigma")
    out["R4"] = res("flag" if bk is not None and bk >= 5 else "pass", sigma=bk)
    return out


def box_snr(flat, sig):
    """Box depth at the ephemeris, its red-noise error and SNR, on one flattened light curve."""
    t, f = np.asarray(flat.time.value, float), v1.vals(flat.flux)
    P, t0, dur = sig["period"], sig["t0"], sig["duration"]
    oot = ~v1.in_transit(t, P, t0, dur, 3.0)
    sw, sr, _ = v1.noise_model(t, f, oot, dur)
    eps, d_i, n_i = v1.box_depths(t, f, P, t0, dur)
    cad = np.median(np.diff(t))
    full = n_i >= 0.5 * dur / cad
    if not full.any():
        return None
    use = v1.in_transit(t, P, t0, dur) & np.isin(v1.epoch_index(t, P, t0), eps[full])
    depth = 1 - np.mean(f[use])
    err = v1.depth_err(sw, sr, int(n_i[full].sum()), int(full.sum()))
    w = 1 / (sw ** 2 / n_i[full] + sr ** 2)
    mu = np.sum(w * d_i[full]) / w.sum()
    chi2 = float(np.sum(w * (d_i[full] - mu) ** 2))
    p = float(stats.chi2.sf(chi2, full.sum() - 1)) if full.sum() >= 2 else None
    return {"depth": float(depth), "err": float(err), "snr": float(depth / err) if err > 0 else 0.0,
            "chi2_p": p}


def own_photometry(star, s):
    """A separate light curve of one sector: the SPOC aperture of the target pixel file, one pixel
    larger, on the background-subtracted FLUX."""
    tpf = L.lk.read(L.tpf_file(star["tic"], s), quality_bitmask="default")
    ap = ndimage.binary_dilation(tpf.pipeline_mask, structure=np.ones((3, 3), bool))
    lc = tpf.to_lightcurve(aperture_mask=ap)
    med = np.nanmedian(v1.vals(lc.flux))
    if not med > 0:  # v1.clean divides by the median, so one of zero or less flips the light curve
        raise L.BadSector(f"sector {s}: own photometry median {med:.1f} is zero or less")
    lc = v1.mask_orbit_edges(v1.clean(lc))
    lc.meta["SECTOR"] = s
    return lc


QLP_URI = "mast:HLSP/qlp/s{s:04d}/{a}/{b}/{c}/{d}/hlsp_qlp_tess_ffi_s{s:04d}-{tid}_tess_v{v}_llc.fits"
QLP_DIR = os.environ.get("V2_QLP_DIR") or os.path.join(L.ROOT, "data", "qlp_v2")


def qlp_sector(tic, s):
    """The QLP light curve of one sector by its direct MAST address, SAP_FLUX, the highest
    version (v02 before v01, as v1). None when QLP has no file for the star."""
    tid = f"{tic:016d}"
    for v in ("02", "01"):
        uri = QLP_URI.format(s=s, a=tid[0:4], b=tid[4:8], c=tid[8:12], d=tid[12:16], tid=tid, v=v)
        dest = os.path.join(QLP_DIR, f"s{s:04d}", os.path.basename(uri))
        try:
            p = net.fetch_file("mast", L.v1ffi.LC_URL + uri, dest)
        except net.NotFound:
            continue
        x = L.lk.read(p, flux_column="sap_flux", quality_bitmask="default")
        x = v1.mask_orbit_edges(v1.clean(x))
        x.meta["SECTOR"] = s
        return x
    return None


def v7(sig, star, ctx, inject=None):
    """V7: QLP SAP flux where QLP has the star, else separate photometry, both through L2 and L3
    with the transit masked."""
    sectors = star["search_sectors"]
    lcs, source = [], None
    try:
        for s_ in sectors:
            x = qlp_sector(star["tic"], s_)
            if x is not None:
                lcs.append(x)
        source = "QLP" if lcs else None
    except net.Unavailable as e:
        return res(net.UNAVAILABLE, cause="network", cause_class=net.RETRYABLE, detail=str(e))
    if not lcs:
        try:
            lcs = [own_photometry(star, s_) for s_ in sectors]
            source = "own photometry"
        except net.Unavailable as e:
            return res(net.UNAVAILABLE, cause="network", cause_class=net.RETRYABLE, detail=str(e))
        except L.BadSector as e:  # as change 10 for DV: no V7 on that photometry, no crash
            return res(net.UNAVAILABLE, cause="own photometry median zero or less", cause_class=net.FINAL,
                       detail=str(e))
    if inject is not None:
        for x in lcs:
            x.flux = x.flux * inject(x.time.value)
    P, t0, dur = sig["period"], sig["t0"], sig["duration"]
    mfn = lambda t: v1.in_transit(t, P, t0, dur, scale=v1.mask_scale(P, dur))
    dumps = {x.meta["SECTOR"]: star["dumps"].get(x.meta["SECTOR"], []) for x in lcs}
    _, flat = L.prepare(star, lcs=lcs, dumps=dumps, mask_fn=mfn)
    m = box_snr(flat, sig)
    if m is None:
        return res("flag", source=source, why="no full transit in the second reduction")
    exp = sig["depth"] / m["err"]
    out = dict(source=source, depth=m["depth"], err=m["err"], snr=m["snr"], expected_snr=float(exp))
    if exp < 7:
        return res("flag", **out, why="expected SNR under 7")
    return res("fail", **out) if m["snr"] < 3 else res("pass", **out)


def dv(sig, star, ctx, inject=None):
    """DV: per-transit depths disagree at p under 0.001 in both PDCSAP and SAP."""
    p_pdc = sig.get("depth_chi2_p")
    lcs = []
    for s in star["search_sectors"]:
        try:
            x, _ = L.read_sector(star["tic"], s, flux_column="sap_flux")
        except L.BadSector as e:  # a SAP median of zero or less (change 10): no SAP test, no crash
            return res(net.UNAVAILABLE, cause="SAP median zero or less", cause_class=net.FINAL, detail=str(e))
        if inject is not None:
            x.flux = x.flux * inject(x.time.value)
        lcs.append(x)
    P, t0, dur = sig["period"], sig["t0"], sig["duration"]
    mfn = lambda t: v1.in_transit(t, P, t0, dur, scale=v1.mask_scale(P, dur))
    _, flat = L.prepare(star, lcs=lcs, mask_fn=mfn)
    m = box_snr(flat, sig)
    p_sap = m["chi2_p"] if m else None
    both = p_pdc is not None and p_sap is not None and p_pdc < 1e-3 and p_sap < 1e-3
    return res("flag" if both else "pass", p_pdcsap=p_pdc, p_sap=p_sap)


V8_P_ERR_SCALE = 2.0  # RULES_V2.md change 15: the formal period error is about half the real one


def v8(sig, star, ctx, holdout=None):
    """V8: v1 change 6 hold-out test, on the hold-out sector prepared with L1 to L3. The timing
    error uses the formal period error times 2 (change 15)."""
    P, t0, dur = sig["period"], sig["t0"], sig["duration"]
    h = holdout if holdout is not None else star["holdout"]
    s = h.meta["SECTOR"]
    mfn = lambda t: v1.in_transit(t, P, t0, dur, scale=v1.mask_scale(P, dur))
    _, fl = L.prepare(star, lcs=[h], dumps={s: star["dumps"][s]}, mask_fn=mfn,
                      pmax=L.p_max(np.concatenate([np.asarray(x.time.value) for x in star["search"]])))
    t, f = np.asarray(fl.time.value, float), v1.vals(fl.flux)
    cad = np.median(np.diff(t))
    oot = ~v1.in_transit(t, P, t0, dur, scale=v1.mask_scale(P, dur, 3.0))
    sw, sr, _ = v1.noise_model(t, f, oot, dur)
    eps, d_i, n_i = v1.box_depths(t, f, P, t0, dur)
    full = n_i >= 0.5 * dur / cad
    n_tr, n_in = int(full.sum()), int(n_i[full].sum())
    if n_tr == 0:
        return res("flag", prediction="untestable: no transit falls in the hold-out data")
    n_cyc = np.median(np.abs(eps[full]))
    sig_t = float(np.hypot(sig["t0_err"], n_cyc * V8_P_ERR_SCALE * sig["P_err"])) if sig.get("P_err") is not None else np.inf
    shift = 0.0
    if np.isfinite(sig_t) and sig_t <= 0.25 * dur:
        best = -np.inf
        for dt in np.arange(-3 * sig_t, 3 * sig_t + cad, cad):
            mm = v1.in_transit(t, P, t0 + dt, dur)
            if mm.sum() >= 0.5 * n_in:
                dd = 1 - np.mean(f[mm])
                if dd > best:
                    best, shift = dd, float(dt)
    use = v1.in_transit(t, P, t0 + shift, dur) & np.isin(v1.epoch_index(t, P, t0 + shift), eps[full])
    dh = 1 - np.mean(f[use])
    sh = v1.depth_err(sw, sr, n_in, n_tr)
    exp_snr = sig["depth"] / sh
    diff_err = np.sqrt(sh ** 2 + sig["depth_err"] ** 2 + (0.05 * sig["depth"]) ** 2)
    out = dict(holdout_depth=float(dh), holdout_err=float(sh), expected_snr=float(exp_snr),
               timing_err_d=sig_t, p_err_scale=V8_P_ERR_SCALE, holdout_snr=float(dh / sh),
               diff_sigma=float(abs(dh - sig["depth"]) / diff_err))
    if exp_snr < 5 or sig_t > 0.25 * dur:
        return res("flag", **out, prediction=v1.untestable_label(exp_snr, sig_t, dur))
    if out["holdout_snr"] >= 3 and out["diff_sigma"] < 3:
        return res("pass", **out, prediction="pass")
    return res("fail", **out, prediction="fail")


def v9_v10(sig, star, ctx, inject=None):
    """V9 and V10 with v1's code (v1 vet.v9_v10), on the v1 context of TCE and TOI lists."""
    st = dict(star)
    st["search_stitched"] = sig["_raw"]
    r = dict(sig)
    try:
        a, b = v1vet.v9_v10(st, r, ctx["v1ctx"], ctx["all_sectors"], inject=inject)
    except Exception as e:  # v1's own calls: a network error may pass, a code error stays
        neterr = isinstance(e, (OSError, TimeoutError, net.Unavailable)) or "urlopen" in repr(e)
        u_ = res(net.UNAVAILABLE, cause="network" if neterr else "error",
                 cause_class=net.RETRYABLE if neterr else net.FINAL,
                 detail=f"{type(e).__name__}: {e}"[:300])
        return u_, u_
    clean = lambda info: {k: v for k, v in (info or {}).items() if not str(k).startswith("_")}
    return (res(a[0], why=a[1], info=clean(a[2] if len(a) > 2 else {})),
            res(b[0], why=b[1]))


# ------------------------------------------------------------------- known objects

def known_objects(star, ctx):
    """Known objects within 42 arcsec with their periods, from the lists in `ctx["lists"]`
    (TOI, CTOI, NASA planets, NEMESIS II and Gillis et al. rows, Skydex), VSX (from the cone),
    SIMBAD (live, through mirrors) and the two Gaia DR4 candidate tables (live)."""
    ra, dec = ctx["target_radec"]
    tic = star["tic"]
    out = []
    for name, df in ctx.get("lists", {}).items():
        if df is None or df.empty:
            continue
        sep = np.hypot((df["ra"] - ra) * np.cos(np.radians(dec)), df["dec"] - dec) * 3600 \
            if "ra" in df else pd.Series(np.inf, index=df.index)
        hit = (df.get("tic", pd.Series(-1, index=df.index)) == tic) | (sep <= R_V1)
        for i, r in df[hit].iterrows():
            out.append({"cat": name, "name": str(r.get("name", "")), "sep": float(sep[i]) if np.isfinite(sep[i]) else 0.0,
                        "P": num(r.get("period"))})
    for o in ctx["objs"]:
        if o["cat"] == "VSX" and np.isfinite(o["sep"]) and o["sep"] <= R_V1:
            out.append({"cat": "VSX", "name": o["name"], "sep": o["sep"], "P": o["P"]})
    for name, label in (("gaia_dr4_planetary_transit", "Gaia DR4 vari_planetary_transit"),
                        ("gaia_dr4_exoplanet_candidates", "Gaia DR4 exoplanet candidates")):
        for _, r in ctx["cats"][name].cone(ra, dec, R_V1).iterrows():
            out.append({"cat": label, "name": f"Gaia DR4 {r['source_id']}", "sep": float(r["sep"]),
                        "P": num(r.get("period"))})
    sim = simbad_cone(ra, dec, ctx.get("simbad_flag"))
    for _, r in pd.read_csv(io.BytesIO(sim)).iterrows():
        sep = float(np.hypot((r["ra"] - ra) * np.cos(np.radians(dec)), r["dec"] - dec) * 3600)
        out.append({"cat": "SIMBAD", "name": str(r["main_id"]), "type": str(r["otype"]),
                    "sep": sep, "P": np.nan})
    return out


KO_N_MAX = 10  # RULES_V2.md, "Changes", 2026-12-19: an alias match counts only for n = 1-10


def ko_alias(P_sig, P_k):
    """P_sig / P_k of a KO alias match: P_k = n x P_sig or P_sig / n for n = 1 to KO_N_MAX, within
    1% of P_k. None when no n matches."""
    for n in range(1, KO_N_MAX + 1):
        if abs(n * P_sig - P_k) < 0.01 * P_k:
            return 1 / n
        if abs(P_sig / n - P_k) < 0.01 * P_k:
            return n
    return None


def ko(sig, star, ctx):
    """KO: an alias match (ko_alias) to a known object within 42 arcsec. The lists are passed in
    `ctx["lists"]` (fetched the day the blocks are built)."""
    fails, flags = [], []
    for o in known_objects(star, ctx):
        if np.isfinite(o.get("sep", np.inf)) and o["sep"] > R_V1:
            continue
        Pk = o.get("P", np.nan)
        if np.isfinite(Pk) and Pk > 0:
            r = ko_alias(sig["period"], Pk)
            (fails if r is not None else flags).append({**o, "multiple": r})
        else:
            flags.append(o)
    nem = "NEMESIS II full table not public on " + ctx.get("nemesis_date", "<date>")
    if fails:
        return res("fail", matches=fails, flags=flags, note=nem)
    return res("flag", matches=flags, note=nem)


# ------------------------------------------------------------------- all tests

ORDER = ["RV", "NSS", "V1", "B1", "B2", "B3", "V3", "V4", "V5", "V6", "V7", "DV", "V8", "V9",
         "V10", "KO", "R1", "R2", "R3", "R4"]
FAIL_TESTS = {"RV", "V1", "B1", "B2", "B3", "V4", "V5", "V7", "V8", "V9", "KO", "R1"}
NOT_APPLICABLE_INJ = "not applicable (injected into the light curve)"  # B1 and B3 in INJ


def context(star, sig, run_ctx):
    """Per-star data shared by the tests: Gaia cone, target match, DR4 id, catalogue objects."""
    m = star["meta"]
    ra0, dec0 = float(m["RA_OBJ"]), float(m["DEC_OBJ"])  # TIC, epoch 2000
    ra, dec = propagate(ra0, dec0, num(m.get("PMRA")), num(m.get("PMDEC")), DR3_EPOCH - TIC_EPOCH)
    ctx = dict(run_ctx)
    ctx["cone"] = gaia_cone(ra, dec)
    tg = target_gaia(ctx["cone"])
    ctx["target_row"] = tg
    ctx["target_gaia_ids"] = {str(int(tg["source_id"]))} if tg is not None else set()
    ctx["target_radec"] = (float(tg["ra"]), float(tg["dec"])) if tg is not None else (ra, dec)
    ctx["dr4"] = None  # filled by the block batch step (run.py), with RV and NSS
    ctx["objs"] = catalogue_objects(ra, dec, run_ctx["cats"])
    cosd = np.cos(np.radians(dec))
    ctx["fp_tois"] = [dict(o, sep=float(np.hypot((o["ra"] - ra) * cosd, o["dec"] - dec) * 3600))
                      for o in run_ctx.get("fp_tois_all", [])
                      if np.isfinite(o["ra"]) and abs(o["dec"] - dec) < R_B2 / 3600
                      and np.hypot((o["ra"] - ra) * cosd, o["dec"] - dec) * 3600 <= R_B2]
    return ctx


def vet(star, sig, run_ctx, skip=(), inject=None, holdout=None):
    """All tests for one signal. `skip` names tests switched off (V1 and KO in EB, KO in K)."""
    import time as _t
    out = {}
    t0 = _t.perf_counter()
    m = from_measure(sig)
    try:
        ctx = context(star, sig, run_ctx)
    except net.Unavailable as e:
        # the tests that need no network keep their results, and a context stub keeps the error
        # for the batch step
        err = str(e)[:300]
        out = {k: m[k] if k in m else res(net.UNAVAILABLE, cause="Gaia context", cause_class=net.RETRYABLE,
                                          detail="no Gaia context: " + err)
               for k in ORDER if k not in skip}
        out["context"] = res(net.UNAVAILABLE, cause="Gaia context", cause_class="retryable", detail=err)
        return out
    t_ctx = _t.perf_counter() - t0
    ctx["v4"], ctx["v5"] = m["V4"]["result"], m["V5"]["result"]
    calls = {"RV": lambda: res("PENDING", detail="block batch step"),
             "NSS": lambda: res("PENDING", detail="block batch step"),
             "V1": lambda: v1_test(sig, star, ctx), "B1": lambda: b1(sig, star, ctx),
             "B2": lambda: b2(sig, star, ctx), "B3": lambda: b3(sig, star, ctx),
             "V3": lambda: v3(sig, star, ctx), "V7": lambda: v7(sig, star, ctx, inject),
             "DV": lambda: dv(sig, star, ctx, inject), "V8": lambda: v8(sig, star, ctx, holdout),
             "KO": lambda: ko(sig, star, ctx)}
    if inject is not None:  # the injection is in the light curve only (RULES_V2.md, "Changes", 2026-12-19)
        calls["B1"] = calls["B3"] = lambda: res(NOT_APPLICABLE_INJ)
    v9v10 = None
    for k in ORDER:
        if k in skip:
            continue
        t1 = _t.perf_counter()
        if k in m:
            out[k] = m[k]
        elif k in ("V9", "V10"):
            if v9v10 is None:
                v9v10 = v9_v10(sig, star, ctx, inject)
            out[k] = v9v10[0] if k == "V9" else v9v10[1]
        else:
            out[k] = net.tested(calls[k])
        out[k] = dict(out[k], wall_s=round(_t.perf_counter() - t1, 2))
    tg = ctx["target_row"]
    from search import star_rm
    out["context"] = {"result": "info", "wall_s": round(t_ctx, 2),
                      "dr3": None if tg is None else str(int(tg["source_id"])),
                      "ra": None if tg is None else float(tg["ra"]),
                      "dec": None if tg is None else float(tg["dec"]),
                      "pmra": None if tg is None else num(tg["pmra"]),
                      "pmdec": None if tg is None else num(tg["pmdec"]),
                      "mass": star_rm(star["meta"])[1]}
    return out


def summary(tests):
    fails = [k for k, v in tests.items() if k in FAIL_TESTS and v["result"] == "fail"]
    unavailable = [k for k, v in tests.items() if k in FAIL_TESTS and v["result"] in (net.UNAVAILABLE, "PENDING")]
    flags = [k for k, v in tests.items() if v["result"] in ("flag", net.NO_DATA)]
    return {"fails": fails, "unavailable": unavailable, "flags": flags}


# ------------------------------------------------------------------- run context

NEMESIS_PRINTED = [  # NEMESIS II (arXiv 2611.21758), Table 3, the 10 printed rows: TIC, P (d)
    (7322727, 1.90662), (7586683, 3.89912), (8347680, 5.13766), (8415512, 3.55497),
    (9038546, 3.28212), (9472926, 4.25383), (9590211, 4.92074), (11895422, 2.96672),
    (11940899, 3.75792), (18269311, 3.43277)]
GILLIS_NEW = [(149927512, 1.4646834)]  # Gillis, Cloutier and Pass 2026, the one non-TOI candidate
SKYDEX_DIR = os.path.join(L.ROOT, "data", "skydex", "findings")  # a clone of github.com/macrogrants/skydex


def _tic(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return -1


def run_context(toi_csv, ctoi_csv, nasa_csv, nemesis_date, cats_date, tess_ebs_csv):
    """Lists and v1 context shared by every star of a run. The list files are the dated copies
    fetched the day the blocks are built."""
    import re
    toi = pd.read_csv(toi_csv)
    ctoi = pd.read_csv(ctoi_csv)
    nasa = pd.read_csv(nasa_csv, comment="#")
    lists = {
        "TOI": pd.DataFrame({"tic": toi["TIC ID"].map(_tic), "ra": toi["RA"].map(num), "dec": toi["Dec"].map(num),
                             "period": toi["Period (days)"].map(num), "name": "TOI " + toi["TOI"].astype(str),
                             "epoch": toi["Epoch (BJD)"].map(num), "duration_h": toi["Duration (hours)"].map(num)}),
        "CTOI": pd.DataFrame({"tic": ctoi["TIC ID"].map(_tic), "ra": ctoi["RA"].map(num),
                              "dec": ctoi["Dec"].map(num), "period": ctoi["Period (days)"].map(num),
                              "name": "CTOI " + ctoi["CTOI"].astype(str)}),
        "NASA planets": pd.DataFrame({"tic": nasa["tic_id"].astype(str).str.extract(r"(\d+)")[0].map(_tic),
                                      "ra": nasa["ra"].map(num), "dec": nasa["dec"].map(num),
                                      "period": nasa["pl_orbper"].map(num), "name": nasa["pl_name"]}),
        "NEMESIS II (printed rows)": pd.DataFrame(
            [{"tic": t, "period": p, "name": f"NEMESIS II TIC {t}"} for t, p in NEMESIS_PRINTED]),
        "Gillis, Cloutier and Pass 2026": pd.DataFrame(
            [{"tic": t, "period": p, "name": f"Gillis+2026 TIC {t}"} for t, p in GILLIS_NEW]),
    }
    sky = []
    if os.path.isdir(SKYDEX_DIR):
        for fn in sorted(os.listdir(SKYDEX_DIR)):
            if fn.endswith(".md"):
                for t in set(re.findall(r"TIC[ -]?(\d{5,10})", open(os.path.join(SKYDEX_DIR, fn), errors="replace").read())):
                    sky.append({"tic": int(t), "period": np.nan, "name": f"Skydex {fn[:-3]}"})
    lists["Skydex"] = pd.DataFrame(sky)
    fp = toi[toi["TFOPWG Disposition"] == "FP"]
    fp_tois = [{"cat": "FP TOI", "name": f"TOI {r['TOI']}", "ra": num(r["RA"]), "dec": num(r["Dec"]),
                "P": num(r["Period (days)"]), "T0": num(r["Epoch (BJD)"]), "gaia": None,
                "tic": _tic(r["TIC ID"])}
               for _, r in fp.iterrows()]
    import ffi as v1ffi_
    tic, sec = v1ffi_.sector_table()
    starts = np.r_[0, np.flatnonzero(np.diff(tic)) + 1]
    all_sectors = dict(zip(tic[starts].tolist(), np.split(sec, starts[1:])))
    all_sectors = {int(k): [int(x) for x in v] for k, v in all_sectors.items()}
    import cats
    return {"lists": lists, "fp_tois_all": fp_tois, "v1ctx": v1vet.context(),
            "cats": cats.load(cats_date, tess_ebs_csv),
            "all_sectors": all_sectors, "nemesis_date": nemesis_date, "other_signals": []}
