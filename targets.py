"""Build the target lists and the SPOC TCE table, as RULES.md sets out."""
import glob
import os
import re

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
CAT = os.path.join(ROOT, "data", "catalogs")
SEED = 20261214
OVERSAMPLE = 3  # draw extra stars, since some lack a hold-out sector


def toi_cuts(df):
    return df[
        df["TESS Mag"].between(7, 11)
        & df["Period (days)"].between(0.7, 12)
        & df["Depth (ppm)"].between(400, 25000)
    ]


def main():
    toi = pd.read_csv(os.path.join(CAT, "exofop_toi.csv"))
    ctoi = pd.read_csv(os.path.join(CAT, "exofop_ctoi.csv"))
    rng = np.random.default_rng(SEED)

    cols = ["TIC ID", "TOI", "TFOPWG Disposition", "TESS Mag", "Period (days)",
            "Epoch (BJD)", "Duration (hours)", "Depth (ppm)"]
    known = toi_cuts(toi[toi["TFOPWG Disposition"].isin(["CP", "KP"])])
    fp = toi_cuts(toi[toi["TFOPWG Disposition"] == "FP"])
    # one TOI per star, so a star is not drawn twice
    # rows kept: 200 known planets (change 17 needs a third set), 90 false positives
    for name, df, rows in [("known", known, 200), ("fp", fp, 30 * OVERSAMPLE)]:
        df = df.drop_duplicates("TIC ID")
        df = df.iloc[rng.permutation(len(df))][:rows][cols]
        df.to_csv(os.path.join(ROOT, f"targets_{name}.csv"), index=False)
        print(name, len(df))

    # search pool: Sector 27 2-minute targets, Tmag 7-11, not a TOI or CTOI
    s27 = pd.read_csv(os.path.join(CAT, "s027.csv"), comment="#")
    s27 = s27[s27["Tmag"].between(7, 11)]
    known_tics = set(toi["TIC ID"]) | set(ctoi["TIC ID"])
    pool = s27[~s27["TICID"].isin(known_tics)]
    print("sector 27 pool", len(s27), "not TOI/CTOI", len(pool))
    pool = pool.iloc[rng.permutation(len(pool))][:4000]  # changes 13 and 17
    pool.rename(columns={"TICID": "TIC ID"}).to_csv(
        os.path.join(ROOT, "targets_search.csv"), index=False)

    # SPOC TCE table, one row per TCE, with the sectors searched
    rows = []
    for f in sorted(glob.glob(os.path.join(ROOT, "data", "spoc_tce", "*.csv"))):
        s1, s2 = map(int, re.search(r"-s(\d{4})-s(\d{4})_", f).groups())
        d = pd.read_csv(f, comment="#", usecols=[
            "ticid", "tce_plnt_num", "tce_period", "tce_time0bt", "tce_duration",
            "tce_depth", "tce_model_snr", "tce_max_mult_ev", "tce_num_transits"])
        d["sector_first"], d["sector_last"] = s1, s2
        rows.append(d)
    tce = pd.concat(rows, ignore_index=True)
    tce.to_csv(os.path.join(CAT, "spoc_tce_all.csv.gz"), index=False)
    print("SPOC TCEs", len(tce), "stars", tce["ticid"].nunique())


if __name__ == "__main__":
    main()
