"""Gaia DR3, SIMBAD and VizieR facts for TIC 230133616 (Gaia DR3 1649273145380855936).
One query at a time, with waits after a failure. Results are saved as fetched, then printed."""
import os
import time
import urllib.parse
import urllib.request

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = os.path.join(R, "fetched_2026-12-17")
SID = 1649273145380855936
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
RA, DEC = 252.26730178538301, 69.606379601804093

Q = {
    "gaia_source": f"SELECT * FROM gaiadr3.gaia_source WHERE source_id={SID}",
    "gaia_ap": f"SELECT * FROM gaiadr3.astrophysical_parameters WHERE source_id={SID}",
    "gaia_nss_two_body": f"SELECT * FROM gaiadr3.nss_two_body_orbit WHERE source_id={SID}",
    "gaia_nss_accel": f"SELECT * FROM gaiadr3.nss_acceleration_astro WHERE source_id={SID}",
    "gaia_nss_nonlin": f"SELECT * FROM gaiadr3.nss_non_linear_spectro WHERE source_id={SID}",
    "gaia_nss_vim": f"SELECT * FROM gaiadr3.nss_vim_fl WHERE source_id={SID}",
    "gaia_vari_summary": f"SELECT * FROM gaiadr3.vari_summary WHERE source_id={SID}",
    "gaia_vari_class": f"SELECT * FROM gaiadr3.vari_classifier_result WHERE source_id={SID}",
    "gaia_binary_masses": f"SELECT * FROM gaiadr3.binary_masses WHERE source_id={SID}",
    "gaia_cone_30as": ("SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, "
                       "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe, "
                       "DISTANCE(POINT(ra, dec), POINT(%r, %r))*3600 AS sep_arcsec "
                       "FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra, dec), "
                       "CIRCLE(%r, %r, %r)) ORDER BY sep_arcsec" % (RA, DEC, RA, DEC, 30 / 3600)),
}


def tap(url, q, fmt="csv"):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt,
                                   "QUERY": q}).encode()
    for wait in (0, 30, 60, 120):
        time.sleep(wait)
        try:
            with urllib.request.urlopen(url, data=data, timeout=180) as r:
                return r.read()
        except Exception as e:
            print("  retry after", repr(e))
    raise RuntimeError("failed: " + q)


for name, q in Q.items():
    path = os.path.join(F, name + ".csv")
    if not os.path.exists(path):
        open(path, "wb").write(tap(GAIA, q))
    print(name, "rows:", max(sum(1 for _ in open(path)) - 1, 0))

# SIMBAD (sim-tap and sim-id) returned "Page unavailable" on 2026-12-17, so it is not queried.

# El-Badry, Rix and Heintz (2021) wide binaries, matched by Gaia EDR3 source id (same as DR3)
eb = os.path.join(F, "elbadry2021_wide_binaries.tsv")
if not os.path.exists(eb):
    out = b""
    for col in ("Source1", "Source2"):
        url = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/506/2269/catalog"
               f"&-out=Source1&-out=Source2&-out=sep_AU&-out=R_chance_align&{col}={SID}")
        with urllib.request.urlopen(url, timeout=180) as r:
            out += f"# query {col}={SID}\n".encode() + r.read()
    open(eb, "wb").write(out)
print(open(eb).read()[-1500:])
