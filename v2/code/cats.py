"""Local copies of the catalogues that V1, B2 and KO read.

Each catalogue is downloaded once into data/catalogs/v2/ with its fetch date in the file name, and
matched by position on this machine. No test then queries these services star by star.
"""
import io
import os
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import lc as L
import net

DIR = os.path.join(L.ROOT, "data", "catalogs", "v2")
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/"
VIZ_PATH = "viz-bin/asu-tsv"

VIZIER_TABLES = {  # name: (VizieR table, columns)
    "vsx": ("B/vsx/vsx", "Name,Type,Period,Epoch"),
    "ztf_chen2020": ("J/ApJS/249/18/table2", "ID,Type,Per,T0"),
    "asassn_catv2021": ("II/366/catv2021", "ASASSN-V,Type,Per,HJD,GaiaDR3"),
    "gaia_dr3_veb": ("I/358/veb", "Source,Freq,TimeRef,PhaseE1"),
}


def path(name, date):
    return os.path.join(DIR, f"{name}_{date}.csv.gz")


def vizier_table(name, date):
    """A whole VizieR table with J2000 positions (_RAJ2000, _DEJ2000) added by VizieR."""
    out = path(name, date)
    if os.path.exists(out):
        return out
    src, cols = VIZIER_TABLES[name]
    q = {"-source": src, "-out.max": "unlimited", "-out": cols, "-out.add": "_RAJ,_DEJ",
         "-oc.form": "d"}
    import urllib.parse
    body = net.fetch("vizier", VIZ_PATH + "?" + urllib.parse.urlencode(q), wall=7200)
    rows = [ln for ln in body.decode("utf-8", "replace").splitlines() if ln and not ln.startswith("#")]
    df = pd.read_csv(io.StringIO("\n".join([rows[0]] + rows[3:])), sep="\t", dtype=str)
    df.columns = [c.strip() for c in df.columns]
    df = df.apply(lambda s: s.str.strip())
    os.makedirs(DIR, exist_ok=True)
    df.to_csv(out + ".tmp", index=False, compression="gzip")
    os.replace(out + ".tmp", out)
    return out


ID_DTYPE = {"source_id": str, "sid": str, "dr3_source_id": str}  # Gaia IDs read as text


def tap_async(query, upload_ids=None, wall=3600):
    """One ESA Gaia TAP async job (anonymous jobs stop after 60 s), cached like `net.fetch`.
    `upload_ids` (a list of source IDs) is uploaded as table tap_upload.t, column sid."""
    key = net.cache_key("TAP-ASYNC", query, None, list(map(int, upload_ids)) if upload_ids else None)
    body_path, _ = net.cache_paths("gaia", key)
    if os.path.exists(body_path):
        return pd.read_csv(body_path, dtype=ID_DTYPE)
    data = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": query}
    files = None
    if upload_ids:
        rows = "".join(f"<TR><TD>{int(i)}</TD></TR>" for i in upload_ids)
        vot = ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
               '<RESOURCE><TABLE><FIELD name="sid" datatype="long"/><DATA><TABLEDATA>'
               f'{rows}</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>').encode()
        data["UPLOAD"] = "t,param:t"
        files = {"t": ("t.xml", vot, "application/x-votable+xml")}
    try:
        with net.slot("gaia"), net.wall_limit(wall):
            s = net.session()
            r = s.post(GAIA_TAP + "async", data=data, files=files, timeout=net.TIMEOUT,
                       allow_redirects=False)
            job = r.headers.get("Location")
            if not job:
                raise net.Unavailable(f"Gaia async: HTTP {r.status_code}")
            while True:
                ph = s.get(job + "/phase", timeout=net.TIMEOUT).text.strip()
                if ph in ("COMPLETED", "ERROR", "ABORTED"):
                    break
                time.sleep(2)
            if ph != "COMPLETED":
                err = s.get(job + "/error", timeout=net.TIMEOUT).text
                raise net.Unavailable(f"Gaia async {ph}: {err[-300:]}")
            content = s.get(job + "/results/result", timeout=(10, 600)).content
    except (net.WallTimeout, OSError) as e:
        raise net.Unavailable(f"Gaia async: {type(e).__name__}: {e}"[:300])
    except Exception as e:
        if isinstance(e, (net.Unavailable, net.StarTimeout)):
            raise
        raise net.Unavailable(f"Gaia async: {type(e).__name__}: {e}"[:300])
    net._store("gaia", key, query[:200], content, 200)
    return pd.read_csv(io.BytesIO(content), dtype=ID_DTYPE)


DR4_MAX_ROWS = 45000  # anonymous async jobs return at most 50,000 rows


def _dr4_eb_range(a, b, parts, log):
    """Rows of one source_id range, split in halves until the archive's count fits one job.
    LEFT JOIN, so no EB row is lost; the row count must equal the archive's count."""
    n = int(tap_async("SELECT COUNT(*) AS n FROM gaiadr4.vari_eclipsing_binary "
                      f"WHERE source_id >= {a} AND source_id < {b}").iloc[0, 0])
    if n == 0:
        return
    if n > DR4_MAX_ROWS:
        m = a + (b - a) // 2
        _dr4_eb_range(a, m, parts, log)
        _dr4_eb_range(m, b, parts, log)
        return
    d = tap_async(
        "SELECT v.source_id, v.frequency, v.reference_time, v.derived_primary_ecl_phase, "
        "g.ra, g.dec, g.pmra, g.pmdec FROM gaiadr4.vari_eclipsing_binary AS v "
        "LEFT JOIN gaiadr4.gaia_source AS g ON g.source_id = v.source_id "
        f"WHERE v.source_id >= {a} AND v.source_id < {b}")
    if len(d) != n:
        raise net.Unavailable(f"DR4 EB range {a} to {b}: {len(d)} rows, archive count {n}")
    parts.append(d)
    if log:
        print(f"DR4 EB range {a} to {b}: {n} rows", file=log, flush=True)


def dr4_eb(date, log=None):
    """Gaia DR4 vari_eclipsing_binary with positions, complete: each source_id range is split
    until it fits one job, and each job's rows must equal the archive's count."""
    out = path("gaia_dr4_veb", date)
    if os.path.exists(out):
        return out
    parts = []
    _dr4_eb_range(0, 6917528997577384320 + 1, parts, log)
    d = pd.concat(parts)
    total = int(tap_async("SELECT COUNT(*) AS n FROM gaiadr4.vari_eclipsing_binary").iloc[0, 0])
    if len(d) != total:
        raise net.Unavailable(f"DR4 EB: {len(d)} rows, archive count {total}")
    os.makedirs(DIR, exist_ok=True)
    d.to_csv(out + ".tmp", index=False, compression="gzip")
    os.replace(out + ".tmp", out)
    return out


def dr4_small(name, date):
    """The two small DR4 candidate tables of KO, with positions and periods."""
    out = path(name, date)
    if os.path.exists(out):
        return out
    q = {"gaia_dr4_planetary_transit":
         "SELECT t.source_id, t.transit_period AS period, t.transit_reference_time, g.ra, g.dec, "
         "g.pmra, g.pmdec FROM gaiadr4.vari_planetary_transit AS t "
         "JOIN gaiadr4.gaia_source AS g ON g.source_id = t.source_id",
         "gaia_dr4_exoplanet_candidates":
         "SELECT c.source_id, c.gaia_candidate_id, c.origin, c.solution_type, n.period, g.ra, g.dec, "
         "g.pmra, g.pmdec FROM gaiadr4.gaia_exoplanet_candidates AS c "
         "JOIN gaiadr4.gaia_source AS g ON g.source_id = c.source_id "
         "LEFT JOIN gaiadr4.nss_two_body_orbit AS n ON n.source_id = c.source_id"}[name]
    d = tap_async(q)
    os.makedirs(DIR, exist_ok=True)
    d.to_csv(out + ".tmp", index=False, compression="gzip")
    os.replace(out + ".tmp", out)
    return out


def dr4_eb_fill_positions(date):
    """Positions for the DR4 EBs that have no row in gaiadr4.gaia_source, from
    gaiadr4.all_source_astrometry (one uploaded ID join), with its quality flags. Every row then
    has a position; `pos_source` names the table it came from."""
    p = path("gaia_dr4_veb", date)
    d = pd.read_csv(p, dtype=ID_DTYPE)
    if "pos_source" in d:
        return p
    ids = d.loc[d["ra"].isna(), "source_id"].astype("int64").tolist()
    a = tap_async("SELECT t.source_id, t.ra, t.dec, t.pmra, t.pmdec, t.quality_flag, t.spurious_class, "
                  "t.unreliable_astrometry, t.in_gaia_source FROM tap_upload.t AS u "
                  "JOIN gaiadr4.all_source_astrometry AS t ON t.source_id = u.sid", upload_ids=ids)
    if len(a) != len(ids):
        raise net.Unavailable(f"DR4 EB positions: {len(a)} of {len(ids)} found in all_source_astrometry")
    d["pos_source"] = np.where(d["ra"].isna(), "all_source_astrometry", "gaia_source")
    a = a.set_index("source_id")
    miss = d["ra"].isna()
    for c in ("ra", "dec", "pmra", "pmdec"):
        d.loc[miss, c] = d.loc[miss, "source_id"].map(a[c]).to_numpy()
    for c in ("quality_flag", "spurious_class", "unreliable_astrometry", "in_gaia_source"):
        d[c] = d["source_id"].map(a[c])
    d.to_csv(p + ".tmp", index=False, compression="gzip")
    os.replace(p + ".tmp", p)
    return p


def fetch_all(date):
    """Download every local catalogue of v2 once, for the given date stamp."""
    done = {}
    for name in VIZIER_TABLES:
        done[name] = vizier_table(name, date)
    done["gaia_dr4_veb"] = dr4_eb(date)
    for name in ("gaia_dr4_planetary_transit", "gaia_dr4_exoplanet_candidates"):
        done[name] = dr4_small(name, date)
    done["gaia_dr4_veb"] = dr4_eb_fill_positions(date)
    return done


# ------------------------------------------------------------------- matching

def _xyz(ra, dec):
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


class Cat:
    """A catalogue with a k-d tree on positions, for cone searches on this machine."""

    def __init__(self, df, ra, dec):
        ok = np.isfinite(pd.to_numeric(df[ra], errors="coerce")) & \
            np.isfinite(pd.to_numeric(df[dec], errors="coerce"))
        self.df = df[ok].reset_index(drop=True)
        self.ra = pd.to_numeric(self.df[ra]).to_numpy(float)
        self.dec = pd.to_numeric(self.df[dec]).to_numpy(float)
        self.tree = cKDTree(_xyz(self.ra, self.dec))

    def cone(self, ra, dec, radius_arcsec):
        r = 2 * np.sin(np.radians(radius_arcsec / 3600) / 2)
        idx = self.tree.query_ball_point(_xyz(ra, dec)[0], r)
        d = self.df.iloc[idx].copy()
        cosd = np.cos(np.radians(dec))
        d["sep"] = np.hypot((self.ra[idx] - ra) * cosd, self.dec[idx] - dec) * 3600
        d["_ra"], d["_dec"] = self.ra[idx], self.dec[idx]
        return d.sort_values("sep")


def load(date, tess_ebs_csv):
    """All local catalogues as `Cat` objects."""
    rd = lambda n: pd.read_csv(path(n, date), dtype=str)
    c = {}
    for n in ("vsx", "ztf_chen2020", "asassn_catv2021", "gaia_dr3_veb"):
        c[n] = Cat(rd(n), "_RAJ2000", "_DEJ2000")
    c["gaia_dr4_veb"] = Cat(pd.read_csv(path("gaia_dr4_veb", date), dtype=ID_DTYPE), "ra", "dec")
    for n in ("gaia_dr4_planetary_transit", "gaia_dr4_exoplanet_candidates"):
        c[n] = Cat(pd.read_csv(path(n, date), dtype=ID_DTYPE), "ra", "dec")
    c["tess_ebs"] = Cat(pd.read_csv(tess_ebs_csv), "ra", "dec")
    return c
