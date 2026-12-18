"""Point 5 of "Candidate" for TIC 230133616: TOI, CTOI and planet lists fetched 2026-12-17.
Same match rule as vet.duplicate: on the star or within 42", period within 1% at
factors 1, 2, 3, 4, 5, 1/2, 1/3, 1/4, 1/5. Also lists every entry within 2.5 arcmin."""
import os
import numpy as np
import pandas as pd

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = os.path.join(R, "fetched_2026-12-17")
TIC, RA, DEC, P = 230133616, 252.26730178538301, 69.606379601804093, 23.752733200212887
FACS = (1, 2, 3, 4, 5, 0.5, 1 / 3, 0.25, 0.2)

toi = pd.read_csv(os.path.join(F, "exofop_toi.csv"))
ctoi = pd.read_csv(os.path.join(F, "exofop_ctoi.csv"))
pl = pd.read_csv(os.path.join(F, "nasa_pscomppars.csv"))


def sexa(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
    return c.ra.deg, c.dec.deg


def deg(col_ra, col_dec):
    ra, dec = pd.to_numeric(col_ra, errors="coerce"), pd.to_numeric(col_dec, errors="coerce")
    if ra.isna().all():
        ra, dec = sexa(col_ra.astype(str).values, col_dec.astype(str).values)
    return np.asarray(ra, float), np.asarray(dec, float)


def sep(ra, dec):
    d1, d2 = np.radians(DEC), np.radians(dec)
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(np.radians(ra - RA))
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


rows = []
for name, df, tic, ra, dec, per, what in (
        ("TOI", toi, "TIC ID", "RA", "Dec", "Period (days)", "TOI"),
        ("CTOI", ctoi, "TIC ID", "RA", "Dec", "Period (days)", "CTOI"),
        ("NASA planet", pl, "tic_id", "ra", "dec", "pl_orbper", "pl_name")):
    r, d = deg(df[ra], df[dec])
    s = sep(r, d)
    t = pd.to_numeric(df[tic].astype(str).str.extract(r"(\d+)")[0], errors="coerce")
    print(f"{name}: {len(df)} rows; on TIC {TIC}: {(t == TIC).sum()}; within 42\": {(s <= 42).sum()}; "
          f"within 150\": {(s <= 150).sum()}")
    for i in np.flatnonzero((s <= 150) | (t == TIC)):
        p = pd.to_numeric(df[per].iloc[i], errors="coerce")
        m = [k for k in FACS if np.isfinite(p) and p > 0 and abs(P / (p * k) - 1) < 0.01]
        rows.append((name, df[what].iloc[i], int(t.iloc[i]) if np.isfinite(t.iloc[i]) else None,
                     round(float(s[i]), 1), p, m))
for x in rows:
    print("  ", x)
dup = [x for x in rows if (x[3] <= 42 or x[2] == TIC) and x[5]]
print("duplicate:", dup if dup else "none")
