# TESS-SPOC FFI transit search of 600 stars

A search for transiting planets in TESS-SPOC full-frame-image light curves of 600 stars (sectors 56
to 86, Tmag 10 to 13.5, no 2-minute data, no TOI). The rules, thresholds and vetting tests were fixed
in `RULES_DISCOVERY.md` before the search ran.

**Result:** no planet candidate. One signal, on TIC 230133616, passed every automatic test. The
review found it to be likely an eclipsing binary with a low-mass star. The search recovered 16 of
24 and 11 of 17 known planets, and 40.7% and 34.0% of injected transits outside its blind period
windows.

The second search, of 7,816 M dwarfs, is in `v2/`.

Analysis with Claude via Claude Code.

## Contents

| Path | What it holds |
|---|---|
| `RULES_DISCOVERY.md` | The search rules, with every change in "Changes" |
| `RULES.md`, `PLAN_DISCOVERY.md` | The earlier method that the rules build on, and the reasons behind the rules |
| `results/discovery/SEARCH_REPORT.md` | The final report: blocks, errors, the one signal, completeness |
| `results/discovery/review_TIC230133616/` | The review of TIC 230133616 (`REVIEW.md`, figures, scripts, its numbers in `data/`, and CSVs of the values read from web pages) |
| `results/catalogue_audit_2026-12-17/` | Audit of known planets listed in the TESS EB catalogue and VSX, with a CSV of the values read from its web pages |
| `results/discovery_blocks.json` | The star lists of every block, fixed before the first block ran |
| `results/discovery/threshold_A.json`, `threshold_B.json` | The detection thresholds of the two pools |
| `*.py`, `run_*.sh` | The method code and the run scripts |

## How to rerun

1. Install [uv](https://docs.astral.sh/uv/). Run `uv sync`. The project uses Python 3.14 and the
   versions pinned in `uv.lock`.
2. Put the catalogues in `data/catalogs/`, under the names that `RULES_DISCOVERY.md` and the code
   use.
   - Run `uv run python catalogs.py`. It downloads the TESS EB catalogue, the VSX eclipsing
     binaries, the TESS-SPOC DV index, the TESS-SPOC target positions and the Gaia DR3 eclipsing
     binaries.
   - Download the ExoFOP TOI and CTOI lists and the NASA Exoplanet Archive `pscomppars` table.
   - Download the SPOC TCE statistics files from MAST into `data/spoc_tce/`. Then run
     `uv run python targets.py` to build `spoc_tce_all.csv.gz`.
3. Run `./run_search.sh` for blocks SEARCH-A and SEARCH-B. It uses the block lists and thresholds
   in `results/`. Light curves are downloaded from MAST on first use and kept in `data/`.
4. To redo the calibration and the scored blocks, run `./run_discovery_steps.sh`, then
   `./run_change_round.sh`. These scripts write new thresholds over the ones in `results/`.

The search used catalogues fetched on 2026-12-15. Catalogues fetched later can differ, so a rerun
can give different vetting results. The review scripts in
`results/discovery/review_TIC230133616/scripts/` need inputs that this repository does not hold. These are
the SEARCH-B block output, the catalogue replies fetched for the review, and the light curves.

## Data

All data are public. Light curves and DV files come from MAST (TESS-SPOC HLSP,
https://archive.stsci.edu/hlsp/tess-spoc). This repository holds no light curves or catalogue
copies.

## Licence

The code is under the MIT License (`LICENSE`).
