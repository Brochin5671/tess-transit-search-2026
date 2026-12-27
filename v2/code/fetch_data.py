"""Fetches the lists and catalogues that the search reads into data/, and writes stars.json and lists.json.

    uv run python v2/code/fetch_data.py

A file that exists is kept, so a second run fetches only what is missing. A step that fails is named at the end.
"""
import csv
import glob
import json
import os
import re
import shutil
import sys
import time

import pandas as pd

import blocks
import catalogs as v1cat
import cats
import lc
import net

ROOT, CAT = lc.ROOT, blocks.CAT
TODAY = time.strftime("%Y-%m-%d")
TCE_PAGE = "https://archive.stsci.edu/missions/tess/catalogs/tce/"
TCE_COLS = ["ticid", "tce_plnt_num", "tce_period", "tce_time0bt", "tce_duration", "tce_depth", "tce_model_snr",
            "tce_max_mult_ev", "tce_num_transits"]


def orbit_times():
    net.fetch_file("tess", "https://tess.mit.edu/public/files/TESS_orbit_times.csv", lc.ORBIT_TIMES)


def sector_dates():
    """The first and last day of each sector, from the orbit times."""
    if os.path.exists(blocks.DATES):
        return
    d = {}
    for r in csv.reader(open(lc.ORBIT_TIMES)):
        if r and r[0].isdigit():
            first, last = d.get(r[0], (r[2], r[3]))
            d[r[0]] = (min(first, r[2]), max(last, r[3]))
    json.dump({s: [pd.Timestamp(x).strftime("%Y %b %d") for x in v] for s, v in d.items()}, open(blocks.DATES, "w"))


def planet_lists():
    """The TOI, CTOI and planet lists of today. The first search's code reads them under its own date."""
    blocks.fetch_lists(TODAY)
    for name in blocks.LIST_URLS:
        copy = v1cat.path(f"{name}_{v1cat.DATE}.csv")
        if not os.path.exists(copy):
            shutil.copy(blocks.list_path(name, TODAY), copy)


def tce_table():
    """One table of the SPOC transit statistics files, one row for each signal."""
    out = os.path.join(CAT, "spoc_tce_all.csv.gz")
    if os.path.exists(out):
        return
    folder = os.path.join(ROOT, "data", "spoc_tce")
    page = net.fetch("mast", TCE_PAGE, use_cache=False).decode()
    for name in sorted(set(re.findall(r"tess\d+-s\d{4}-s\d{4}_dvr-tcestats\.csv", page))):
        net.fetch_file("mast", TCE_PAGE + name, os.path.join(folder, name))
    tables = []
    for f in sorted(glob.glob(os.path.join(folder, "*.csv"))):
        first, last = map(int, re.search(r"-s(\d{4})-s(\d{4})_", f).groups())
        tables.append(pd.read_csv(f, comment="#", usecols=TCE_COLS).assign(sector_first=first, sector_last=last))
    pd.concat(tables, ignore_index=True).to_csv(out, index=False)


def inputs():
    """stars.json, the stars of searched_stars.csv in their order, and lists.json, the files the checks read."""
    with open(os.path.join(ROOT, "v2", "searched_stars.csv")) as fh:
        stars = [{"tic": int(r["tic"]), "run": [int(s) for s in r["sectors_searched"].split()], "hold": int(r["hold_out_sector"])}
                 for r in csv.DictReader(fh)]
    json.dump(stars, open("stars.json", "w"))
    path = {k: os.path.relpath(blocks.list_path(n, TODAY), ROOT) for k, n in
            (("toi_csv", "exofop_toi"), ("ctoi_csv", "exofop_ctoi"), ("nasa_csv", "nasa_pscomppars"))}
    json.dump({**path, "nemesis_date": TODAY, "cats_date": TODAY,
               "tess_ebs_csv": os.path.relpath(v1cat.path(f"tess_ebs_{v1cat.DATE}.csv"), ROOT)}, open("lists.json", "w"), indent=1)


def main():
    os.makedirs(blocks.V2CAT, exist_ok=True)
    failed = []
    for step in (orbit_times, sector_dates, planet_lists, v1cat.tess_ebs, v1cat.vsx_ebs, v1cat.gaia_ebs, v1cat.dv_index,
                 lc.v1ffi.fetch_lists, tce_table, lambda: cats.fetch_all(TODAY), inputs):
        name = "gaia and vizier tables (cats.py)" if step.__name__ == "<lambda>" else step.__name__
        t = time.time()
        try:
            step()
            print(f"{name}: done in {time.time() - t:.0f} s", flush=True)
        except Exception as e:  # noqa: BLE001  (the other steps still run)
            failed.append(name)
            print(f"{name}: failed, {type(e).__name__}: {str(e)[:300]}", flush=True)
    if failed:
        sys.exit("Run the command again for: " + ", ".join(failed))


if __name__ == "__main__":
    main()
