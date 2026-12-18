"""Blending check for TIC 230133616. Review only (2026-12-18): no rule, threshold or code of the
method changes.

1. Known eclipsing binaries and variables within 10 arcmin: TESS EB catalogue (VizieR v1.0, the
   local v1.0 copy and the live catalogue), VSX, Gaia DR3 vari_eclipsing_binary, ZTF (Chen et al.
   2020) and ASAS-SN (Jayasinghe et al.). Each one with a period is tested for an ephemeris match
   with the transit by the method of Coughlin et al. (2014, AJ 147, 119, section 3.2), at period
   ratios 1, 2, 1/2, 3, 1/3, 3/2 and 2/3, and at the nearest integer ratio.
2. Every Gaia DR3 star within 2 arcmin that could make the dip if fully eclipsed, and whether the
   SPOC DV difference-image centroid (sectors 56 to 69) already excludes it.

Every reply is saved in fetched_2026-12-18/. The numbers go to data/blend_check.json.
"""
import html
import json
import os
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from io import StringIO
from math import gcd

import numpy as np
import pandas as pd
from scipy.special import erfcinv

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
OUT = os.path.join(HERE, "fetched_2026-12-18")
DV = os.path.join(ROOT, "data", "spoc_ffi_dv",
                  "hlsp_tess-spoc_tess_phot_0000000230133616-s0056-s0069_tess_v1_dvr.xml")
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
LIVE = "https://tessebs.villanova.edu/search_results?"

TIC = 230133616
GAIA_ID = 1649273145380855936
RA, DEC = 252.267302, 69.606380
P_A = 23.753045           # d, all-sector fit (REVIEW.md)
T_A = 2460465.01326       # BJD_TDB, t0 BTJD 3465.01326
DEPTH = 6218e-6           # model depth at mid-transit, relative to the target's flux
RATIOS = [(1, 1), (2, 1), (1, 2), (3, 1), (1, 3), (3, 2), (2, 3)]  # P_A / P_B = p / q
SIG_P_MIN, SIG_T_MIN = 3.5, 2.0  # Coughlin et al. (2014), criterion 3
SQ2 = np.sqrt(2.0)


def get(url, name):
    path = os.path.join(OUT, name)
    req = urllib.request.Request(url, headers={"User-Agent": "transit-review-script"})
    with urllib.request.urlopen(req, timeout=180) as r:
        data = r.read()
    with open(path, "wb") as f:
        f.write(data)
    return data.decode("utf-8", "replace")


def vizier(source, radius_arcmin, name, cols="**"):
    q = {"-source": source, "-c": f"{RA} +{DEC}", "-c.rm": radius_arcmin,
         "-out.max": "unlimited", "-out.add": "_r", "-out": cols, "-sort": "_r"}
    text = get(VIZ + "?" + urllib.parse.urlencode(q), name)
    rows = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    if len(rows) < 3:
        return pd.DataFrame()
    body = "\n".join([rows[0]] + rows[3:])
    df = pd.read_csv(StringIO(body), sep="\t", dtype=str)
    df.columns = [c.strip() for c in df.columns]
    df = df.apply(lambda s: s.str.strip())
    return df


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def live_count(params, name):
    text = get(LIVE + urllib.parse.urlencode(params), name)
    t = re.sub(r"<script.*?</script>|<style.*?</style>", "", text, flags=re.S)
    t = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", t)))
    m = re.search(r"(\d+) objects satisfy the search criteria", t)
    return int(m.group(1)) if m else None


def sigma(x):
    return float(SQ2 * erfcinv(x)) if x > 0 else float("inf")


def ephemeris(P_B, T_B):
    """Coughlin et al. (2014) eq. 1 to 3 at each requested ratio P_A / P_B = p / q.

    The periods match at p/q when q P_A = p P_B. dP' is |q P_A - p P_B| over the shorter period,
    which is eq. 1 and 2 for the integer ratios. Events of A and B can coincide only at offsets that
    are multiples of u = P_A / p = P_B / q, so dT' is the offset T_A - T_B in units of u, folded to
    the nearest integer. For the integer ratios u is the shorter period, as in eq. 1 and 2.
    """
    out = []
    ratios = list(RATIOS)
    r = P_A / P_B
    n = int(round(r)) if r >= 1 else int(round(1 / r))
    near = (n, 1) if r >= 1 else (1, n)
    if n >= 1 and near not in ratios:
        ratios.append(near)
    for p, q in ratios:
        g = gcd(p, q)
        p, q = p // g, q // g
        short = min(P_A, P_B)
        dP = abs(q * P_A - p * P_B) / short
        u = P_A / p
        x = (T_A - T_B) / u if np.isfinite(T_B) else np.nan
        dT = abs(x - np.rint(x)) if np.isfinite(x) else np.nan
        sP = sigma(dP) if dP < 1 else 0.0
        sT = sigma(dT) if np.isfinite(dT) else None
        match = bool(sP >= SIG_P_MIN and sT is not None and sT >= SIG_T_MIN)
        out.append({"ratio": f"{p}/{q}", "dP": dP, "sigma_P": sP,
                    "dT": None if not np.isfinite(dT) else float(dT), "sigma_T": sT,
                    "match": match})
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    res = {"fetched_utc": stamp, "P_A": P_A, "T_A_BJD": T_A, "depth": DEPTH}

    # ---------------------------------------------------------- 1. catalogues within 10 arcmin
    vsx = vizier("B/vsx/vsx", 10, "vsx_10am.tsv")
    tebs = vizier("J/ApJS/258/16/tess-ebs", 10, "tess_ebs_v1_vizier_10am.tsv")
    veb = vizier("I/358/veb", 10, "gaia_dr3_veb_10am.tsv")
    ztf2 = vizier("J/ApJS/249/18/table2", 10, "ztf_chen2020_table2_10am.tsv")
    ztf3 = vizier("J/ApJS/249/18/table3", 10, "ztf_chen2020_table3_10am.tsv")
    asas = vizier("II/366/catv2021", 10, "asassn_catv2021_10am.tsv")

    loc = pd.read_csv(os.path.join(ROOT, "data", "catalogs", "tess_ebs_2026-12-15.csv"))
    c = np.sin(np.radians(DEC)) * np.sin(np.radians(loc.dec)) + np.cos(np.radians(DEC)) * \
        np.cos(np.radians(loc.dec)) * np.cos(np.radians(loc.ra - RA))
    loc_sep = np.degrees(np.arccos(np.clip(c, -1, 1))) * 60
    dra = 10 / 60 / np.cos(np.radians(DEC))
    box = {"tic__ra_min": round(RA - dra, 3), "tic__ra_max": round(RA + dra, 3),
           "tic__dec_min": round(DEC - 10 / 60, 3), "tic__dec_max": round(DEC + 10 / 60, 3),
           "ambiguous": 1, "single": 1, "pulsating": 1, "heartbeat": 1, "multis": 1}
    live = {
        "box_in_catalogue": live_count({**box, "incat_only": 1}, "tessebs_live_box_incat.html"),
        "box_all": live_count(box, "tessebs_live_box_all.html"),
        "tic_230133616": live_count({"tic": TIC}, "tessebs_live_tic230133616.html"),
        "tic_230131595": live_count({"tic": 230131595}, "tessebs_live_tic230131595.html"),
        "control_tic_399860444": live_count({"tic": 399860444},
                                            "tessebs_live_control_tic399860444.html"),
        "control_box_tres2": live_count(
            {"tic__ra_min": 286.70, "tic__ra_max": 286.92, "tic__dec_min": 49.24,
             "tic__dec_max": 49.40, "ambiguous": 1, "single": 1, "pulsating": 1,
             "heartbeat": 1, "multis": 1, "incat_only": 1},
            "tessebs_live_control_box_tres2.html"),
    }
    res["tess_ebs"] = {"vizier_v1_rows": len(tebs),
                       "local_v1_rows_within_10am": int((loc_sep <= 10).sum()),
                       "live": live, "live_box_deg": box}

    objs = []  # every catalogue row within 10 arcmin
    for _, r in vsx.iterrows():
        objs.append({"cat": "VSX", "name": r["Name"], "sep_am": num(r["_r"]), "type": r["Type"],
                     "P": num(r.get("Period")), "T0": num(r.get("Epoch")),
                     "T0_sys": "HJD (VSX epoch of max or min)", "mag": r.get("max")})
    for _, r in veb.iterrows():
        f = num(r["Freq"])
        P = 1 / f
        objs.append({"cat": "Gaia DR3 vari_eclipsing_binary", "name": f"Gaia DR3 {r['Source']}",
                     "sep_am": num(r["_r"]), "type": r["ModelType"], "P": P,
                     "T0": num(r["TimeRef"]) + 2455197.5 + num(r["PhaseE1"]) * P,
                     "T0_sys": "JD-2455197.5 (Gaia, barycentric) + PhaseE1 x P",
                     "rank": num(r["Rank"])})
    for _, r in ztf2.iterrows():
        objs.append({"cat": "ZTF (Chen+2020) table2", "name": r["ID"], "sep_am": num(r["_r"]),
                     "type": r["Type"], "P": num(r["Per"]), "T0": num(r["T0"]) + 2400000.5,
                     "T0_sys": "HJD of minimum (T0 + 2400000.5)", "mag": r.get("rmag")})
    for _, r in ztf3.iterrows():
        for band in ("g", "r"):
            P = num(r[f"Per-{band}"])
            if np.isfinite(P):
                objs.append({"cat": "ZTF (Chen+2020) table3, suspected", "name": r["ID"],
                             "sep_am": num(r["_r"]), "type": f"no type ({band} period)",
                             "P": P, "T0": np.nan, "T0_sys": "none",
                             "logFAP": num(r[f"log(FAP-{band})"])})
    for _, r in asas.iterrows():
        objs.append({"cat": "ASAS-SN catv2021", "name": "ASASSN-V " + r["ASASSN-V"],
                     "sep_am": num(r["_r"]), "type": r["Type"], "P": num(r["Per"]),
                     "T0": num(r["HJD"]), "T0_sys": "HJD (epoch_hjd)", "TIC": r.get("TIC"),
                     "GaiaDR3": r.get("GaiaDR3")})

    for o in objs:
        o["tests"] = ephemeris(o["P"], o["T0"]) if np.isfinite(o["P"]) and o["P"] > 0 else None
        o["any_match"] = bool(o["tests"] and any(t["match"] for t in o["tests"]))
        o["best_sigma_P"] = max(t["sigma_P"] for t in o["tests"]) if o["tests"] else None
    res["catalogue_objects"] = objs
    res["ephemeris_matches"] = [o["name"] for o in objs if o["any_match"]]

    # ---------------------------------------------------------- 2. Gaia stars within 2 arcmin
    g = vizier("I/355/gaiadr3", 2, "gaia_dr3_2am.tsv",
               cols="Source,RA_ICRS,DE_ICRS,Plx,pmRA,pmDE,RUWE,Gmag,BPmag,RPmag,BP-RP")
    tic = vizier("IV/39/tic82", 2.2, "tic82_2am.tsv",
                 cols="TIC,RAJ2000,DEJ2000,GAIA,Tmag,Gmag,Disp,Rcont")
    for col in ("RA_ICRS", "DE_ICRS", "Gmag", "BPmag", "RPmag", "BP-RP", "RUWE", "_r", "Plx"):
        g[col] = pd.to_numeric(g[col], errors="coerce")
    tic["Tmag"] = pd.to_numeric(tic["Tmag"], errors="coerce")
    by_dr2 = {s: row for s, row in tic.set_index("GAIA", drop=False).iterrows() if s}
    tgt = g[g["Source"] == str(GAIA_ID)].iloc[0]
    T_t = float(tic[tic["TIC"] == str(TIC)]["Tmag"].iloc[0])
    T_LIM = T_t - 2.5 * np.log10(DEPTH)  # faintest Tmag that can make the dip, fully eclipsed
    res["T_limit"] = T_LIM

    root = ET.parse(DV).getroot()
    ms = [e for e in root.iter() if e.tag.endswith("msTicCentroidOffsets")][0]
    off = {}
    for e in ms:
        off[e.tag.split("}")[1]] = (float(e.get("value")), float(e.get("uncertainty")))
    oRA, sRA = off["meanRaOffset"]
    oDE, sDE = off["meanDecOffset"]
    sSky = off["meanSkyOffset"][1]
    res["dv_centroid"] = {"file": os.path.basename(DV), "ra_offset": [oRA, sRA],
                          "dec_offset": [oDE, sDE], "sky_offset": list(off["meanSkyOffset"])}

    stars = []
    for _, r in g.iterrows():
        if r["Source"] == str(GAIA_ID):
            continue
        t = by_dr2.get(r["Source"])
        T = float(t["Tmag"]) if t is not None and np.isfinite(t["Tmag"]) else np.nan
        T_src = "TIC 8.2" if np.isfinite(T) else "no TIC match"
        # With no Tmag, the star could make the dip only if G - Tmag >= G - T_LIM.
        ratio = 10 ** (-0.4 * (T - T_t)) if np.isfinite(T) else np.nan
        need = DEPTH / ratio if np.isfinite(T) else np.nan
        dx = (r["RA_ICRS"] - tgt["RA_ICRS"]) * np.cos(np.radians(DEC)) * 3600
        dy = (r["DE_ICRS"] - tgt["DE_ICRS"]) * 3600
        # Separation of the star from the difference-image source, for either sign convention of
        # the DV offset; the smaller one is kept.
        d = min(np.hypot(dx - oRA, dy - oDE), np.hypot(dx + oRA, dy + oDE))
        stars.append({"source_id": r["Source"], "sep_as": float(np.hypot(dx, dy)),
                      "G": float(r["Gmag"]), "Tmag": float(T), "Tmag_src": T_src,
                      "TIC": None if t is None else t["TIC"],
                      "flux_ratio": float(ratio), "depth_needed": float(need),
                      "could": bool(need <= 1.0),
                      "G_minus_T_needed": None if np.isfinite(T) else float(r["Gmag"] - T_LIM),
                      "BP_RP": float(r["BP-RP"]), "from_dv_source_as": float(d),
                      "dv_sigma": float(d / sSky), "dv_excludes": bool(d / sSky >= 3.0)})
    stars.sort(key=lambda s: s["sep_as"])
    res["target"] = {"Tmag": T_t, "G": float(tgt["Gmag"])}
    res["gaia_2am_total"] = len(stars)
    res["gaia_2am_could"] = [s for s in stars if s["could"]]
    res["gaia_2am_cannot"] = [s for s in stars if not s["could"]]

    with open(os.path.join(OUT, "fetch_time_utc.txt"), "w") as f:
        f.write(stamp + "\n")
    with open(os.path.join(HERE, "data", "blend_check.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    return res


if __name__ == "__main__":
    r = main()
    print("fetched", r["fetched_utc"])
    print("TESS EB:", r["tess_ebs"])
    for o in r["catalogue_objects"]:
        best = None
        if o["tests"]:
            best = max(o["tests"], key=lambda t: (t["sigma_P"], t["sigma_T"] or 0))
        print(f"{o['cat']:36s} {o['name']:32s} {o['sep_am']:6.2f}' {str(o['type'])[:28]:28s} "
              f"P={o['P']!s:>14s} match={o['any_match']} best={best}")
    print("DV:", r["dv_centroid"])
    print("target", r["target"], "gaia within 2':", r["gaia_2am_total"])
    for s in r["gaia_2am_could"]:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()})
    print("cannot:", len(r["gaia_2am_cannot"]),
          "brightest T:", min((s["Tmag"] for s in r["gaia_2am_cannot"]), default=None))
