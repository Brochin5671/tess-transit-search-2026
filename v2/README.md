# TESS transit search v2: 7,816 M dwarfs

A search for transiting planets in TESS-SPOC full-frame light curves (sectors 56 to 86) of M dwarfs
that have no 2-minute light curve. The first search, of 600 other stars, is in the main folder.

**Result:** 7,780 stars were searched and there is no planet candidate. One signal came from
TIC 265143271, a candidate four-star system with a probable eclipsing pair. `REPORT.md` has the
details.

![Animation of two stars that circle each other, above the TESS light curve of TIC 265143271. The brightness drops each time one star passes in front of the other.](tic-265143271.gif)

The light curve is real TESS data. The stars are an illustration of the eclipsing pair, and their
sizes and colours are not measured.

Analysis with Claude (Anthropic).

## Contents

| Path | What it holds |
|---|---|
| `REPORT.md` | The result, what the search misses, the 18 signals and the limits |
| `RULES_V2.md` | The rules, with every dated change. It also explains the test names in the tables |
| `searched_stars.csv` | The 7,816 stars, their sectors and what the search gave. The 36 errors have a reason |
| `search_signals.csv` | The 18 signals and the result of every check |
| `known_planets.csv` | Test on 143 known planets |
| `injected_transits.csv` | Test on 1,198 injected transits |
| `false_alarm_stars.csv` | Test for false alarms on 599 stars |
| `known_binaries_test.csv` | Test on 299 known eclipsing binaries |
| `light_curve_265143271.csv` | The folded light curve of TIC 265143271 |
| `tic-265143271.gif` | The animation above |
| `code/animate_265143271.py` | Draws the frames of the animation |
| `code/` | The search code. It uses `lib.py`, `ffi.py`, `vet.py` and `catalogs.py` of the main folder |
| `vetters/` | Pinned versions for LEO-vetter and TRICERATOPS, which run in their own environments |

## How to rerun

Run every command in the main folder of the repository.

1. Do step 1 of the main `README.md`. It installs the code.
2. Install the two vetters.

   ```
   uv sync --directory v2/vetters/leo
   uv sync --directory v2/vetters/triceratops
   ```

3. Fetch the lists and catalogues. The known-object check also reads the entries of
   [Skydex](https://github.com/macrogrants/skydex), so clone it first. `fetch_data.py` also writes
   `stars.json` and `lists.json`, which step 5 reads. If a service is down, run it again later.

   ```
   git clone https://github.com/macrogrants/skydex data/skydex
   uv run python v2/code/fetch_data.py
   ```

4. Measure TIC 265143271 again. It downloads two TESS pixel files. Steps 2 and 3 are not needed if you
   save the [TESS orbit times](https://tess.mit.edu/public/files/TESS_orbit_times.csv) as
   `data/catalogs/tess_orbit_times_2026-12-19.csv`.

   ```
   uv run python v2/code/measure_265143271.py light_curve.csv
   ```

5. Run the search, in 8 batches of up to 1,000 stars. Light curves are downloaded from MAST on first
   use. The original search used 12 processes.

   ```
   uv run python v2/code/run.py SEARCH search stars.json --threshold 10.74 --ctx lists.json --batch 1 --out out/SEARCH_b01.jsonl
   ```

The search used lists fetched on 2026-12-19 and 2026-12-20. Later lists can give other results in the
checks. The stars of the four tests were drawn by `code/blocks.py`. It cannot draw them again here, since
it also reads star lists of the first search that are not in this repository.
