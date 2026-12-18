"""Catalogues for the discovery version (RULES_DISCOVERY.md), each downloaded once with its date.

    uv run python catalogs.py
"""
import gzip
import io
import os
import re
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

import ffi
import lib

DATE = "2026-12-15"
CAT = os.path.join(lib.ROOT, "data", "catalogs")
DV_SCRIPT = ("https://archive.stsci.edu/hlsps/tess-spoc/download_scripts/"
             "hlsp_tess-spoc_tess_phot_{run}_tess_v1_dl-dv.sh")
DV_RUNS = [f"s{s:04d}" for s in range(36, 87)] + ["s0056-s0069"]
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TESS_EBS = ("https://archive.stsci.edu/hlsps/tess-ebs/"
            "hlsp_tess-ebs_tess_lcf-ffi_s0001-s0026_tess_v1.0_cat.csv")


def path(name):
    return os.path.join(CAT, name)


def get(url, data=None, timeout=600):
    with urllib.request.urlopen(url, data=data, timeout=timeout) as r:
        return r.read()


def dv_index():
    """One row per (star, SPOC FFI search) with a TCE: TIC, run, TCE numbers, DV results URI."""
    out = path(f"tess_spoc_dv_index_{DATE}.csv.gz")
    if os.path.exists(out):
        return
    rows = []
    for run in DV_RUNS:
        text = get(DV_SCRIPT.format(run=run)).decode()
        tces, xml = {}, {}
        for m in re.finditer(r"'(https://mast\.stsci\.edu/api/v0\.1/Download/file/\?uri=(mast:HLSP/"
                             r"tess-spoc/[^']*?_phot_(\d{16})-[^']*?_tess_v1_(dvr\.xml|dvs-(\d+)\.pdf)))'",
                             text):
            tic = int(m.group(3))
            if m.group(4) == "dvr.xml":
                xml[tic] = m.group(2)
            else:
                tces.setdefault(tic, set()).add(int(m.group(5)))
        for tic in set(xml) | set(tces):
            rows.append({"tic": tic, "run": run, "n_tce": len(tces.get(tic, ())),
                         "dvr_uri": xml.get(tic)})
    pd.DataFrame(rows).to_csv(out, index=False)


def gaia_ebs():
    """Gaia DR3 eclipsing binaries (I/358/veb) from the CfA VizieR server, in one request.
    Positions are ICRS at epoch 2016. The table has no proper motions, so pmra and pmdec are left
    empty. On 2026-12-15 it agreed exactly with 96,403 rows fetched from the ESA archive."""
    out = path(f"gaia_dr3_eb_{DATE}.csv.gz")
    if os.path.exists(out):
        return
    q = urllib.parse.urlencode({"-source": "I/358/veb", "-out.max": "unlimited",
                                "-out": "Source,Rank,Freq,RA_ICRS,DE_ICRS"})
    v = pd.read_csv(io.BytesIO(get(f"{VIZIER}?{q}", timeout=3600)), sep="\t", comment="#",
                    dtype=str)
    v.columns = [c.strip() for c in v.columns]
    v = v.apply(lambda c: c.str.strip())
    v = v[v["Source"].fillna("").str.fullmatch(r"\d+")].copy()  # drop the unit and dash rows
    d = pd.DataFrame({"source_id": v["Source"].astype("int64"),
                      "ra": pd.to_numeric(v["RA_ICRS"]), "dec": pd.to_numeric(v["DE_ICRS"]),
                      "pmra": np.nan, "pmdec": np.nan, "phot_g_mean_mag": np.nan,
                      "frequency": pd.to_numeric(v["Freq"]),
                      "global_ranking": pd.to_numeric(v["Rank"])})
    d.to_csv(out, index=False)


def vsx_ebs():
    """VSX stars of a type beginning with E, from the CfA VizieR server."""
    out = path(f"vsx_eb_{DATE}.tsv.gz")
    if os.path.exists(out):
        return
    q = urllib.parse.urlencode({"-source": "B/vsx/vsx", "-out.max": "unlimited",
                                "-out": "OID,Name,Type,RAJ2000,DEJ2000,Period", "Type": "E*"})
    raw = get(f"{VIZIER}?{q}", timeout=3600)
    with gzip.open(out + ".tmp", "wb") as fh:
        fh.write(raw)
    os.replace(out + ".tmp", out)


def tess_ebs():
    out = path(f"tess_ebs_{DATE}.csv")
    if not os.path.exists(out):
        open(out + ".tmp", "wb").write(get(TESS_EBS))
        os.replace(out + ".tmp", out)


def target_positions():
    """RA and Dec of every TESS-SPOC target of sectors 56 to 86, for matching to the EB lists."""
    out = path(f"tess_spoc_positions_{DATE}.csv.gz")
    if os.path.exists(out):
        return
    parts = []
    for s in range(ffi.FIRST_200S, 87):
        d = pd.read_csv(io.BytesIO(get(ffi.LIST_URL.format(s))), comment="#", header=None,
                        names=["tic", "ra", "dec"])
        parts.append(d)
    pd.concat(parts).drop_duplicates("tic").to_csv(out, index=False)


def load_vsx():
    with gzip.open(path(f"vsx_eb_{DATE}.tsv.gz"), "rt", errors="replace") as fh:
        lines = [x for x in fh if x.strip() and not x.startswith("#")]
    head = lines[0].rstrip("\n").split("\t")
    rows = [x.rstrip("\n").split("\t") for x in lines[3:]]  # names, units, dashes
    d = pd.DataFrame(rows, columns=head)
    for c in ("RAJ2000", "DEJ2000", "Period"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    return d


# VSX eclipsing binary types: the main types E, EA, EB, EW and the ASAS-3 survey types EC, ED, ESD
# (vsx.aavso.org/index.php?view=about.vartypes). EP is a planetary transit, ELL a rotating
# ellipsoidal variable, EXOR an eruptive star (change round, RULES_DISCOVERY.md, 2026-12-17).
VSX_EB_TYPES = {"E", "EA", "EB", "EW", "EC", "ED", "ESD"}


def vsx_is_eb(vtype):
    """True when a part of the type ("+" is AND, "|" is OR) is an EB type, its subtype after "/"
    and the uncertainty mark ":" removed, and no part is EP."""
    parts = [x.replace(":", "").split("/")[0].replace(":", "")
             for x in re.split(r"[+|]", str(vtype).strip())]
    return "EP" not in parts and any(x in VSX_EB_TYPES for x in parts)


if __name__ == "__main__":
    for f in (tess_ebs, vsx_ebs, dv_index, target_positions, gaia_ebs):
        t = time.time()
        f()
        print(f.__name__, f"{time.time() - t:.0f} s", flush=True)
