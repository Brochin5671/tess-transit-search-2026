# Search rules

Written 2026-12-14, before any light curve was downloaded or looked at. A rule added or changed after
this date is listed under "Changes" with its date and reason.

## Data

- TESS SPOC 2-minute PDCSAP light curves from MAST, default quality mask.
- Search set: the first run of consecutive SPOC 2-minute sectors, at most 3 sectors.
- Hold-out set: the nearest later sector not in the search set, or else the nearest earlier one. The
  search never sees it. It is used only for the prediction test.
- A star needs a search set and a hold-out sector.

## Samples

Each sample is drawn at random with a fixed seed, from the ExoFOP-TESS TOI list or the MAST target
lists, with the same cuts: TESS magnitude 7 to 11, and for TOIs a period of 0.7 to 12 days and a
depth of 400 to 25,000 ppm.

| Sample | Source | Size | Purpose |
|---|---|---|---|
| Known planets | TOIs with TFOPWG disposition CP or KP | 30 | Recovery test |
| Known false positives | TOIs with TFOPWG disposition FP | 30 | Vetting test |
| Injections | Search stars, with fake transits added | 300 | Completeness against SNR |
| Inverted | Search stars, with the flux turned upside down | all search stars | False alarm rate from noise |
| Search | 2-minute targets that are not TOIs or CTOIs | 300 | New signals |

## Detrending and search

1. Remove NaNs. Clip upward outliers above 4 sigma only, so a dip is never clipped.
2. Flatten with a Savitzky-Golay filter, window 1.0 day, order 2.
3. Bin to 10 minutes for the search only. All measurements use the 2-minute data.
4. BLS (lightkurve, astropy) over periods 0.5 days to the smaller of 20 days and a third of the
   search span, durations 1 to 8 hours.
5. Take the strongest peak. Mask it, flatten again with the transit masked, and search again. Stop
   after 3 signals.

## Detection rules (all must pass)

| Rule | Test |
|---|---|
| D1 | At least 3 transits, each with at least half its points present |
| D2 | Red-noise SNR at least 7.1. Depth error is `sqrt(sw^2/N_in + sr^2/N_tr)` after Pont et al. 2006, with `sr` from the scatter of out-of-transit data binned to the transit duration |
| D3 | Noise-at-other-times test. Mask the real transits. Measure the box depth at many other periods and phases with the same duration. The signal must sit at least 7.1 robust sigma above that null spread and above every null depth |
| D4 | No single transit gives more than half of the total signal |
| D5 | TLS, run on its own, finds the same period within 0.5%, or a factor 2 of it |

## Vetting tests (Step 4 of the guide)

| Test | Fail | Flag |
|---|---|---|
| Odd-even depths | Difference at least 3 sigma | |
| Secondary eclipse at phase 0.5 | At least 3 sigma and at least 10% of the primary depth | Any other at least 3 sigma secondary, or a dip of at least 5 sigma at any other phase |
| Shape | Planet radius from depth and TIC radius above 2 Jupiter radii | Ingress over 40% of the total duration (V shape) |
| Centroid | | In-transit shift at least 3 sigma |
| Stellar density | | Transit density over TIC density outside 0.2 to 5 |
| Prediction | Hold-out sector misses the transit (below 3 sigma) or its depth differs by at least 3 sigma, when the expected hold-out SNR is at least 5 and the timing error is below a quarter of the duration | Untestable otherwise |
| Asteroid | | Background flux (SAP_BKG) rises by at least 5 sigma during a transit |
| Depth consistency | | Per-transit depths disagree, chi-square p below 0.001 |

## Mission pipeline

- Compare each signal with the SPOC TCE lists for the same star, at the same period or a factor 2 or
  3 of it.
- A SPOC TCE on a star that is not a TOI was not promoted by the TESS team. Trust the pipeline. The
  signal is not a candidate.
- No SPOC TCE, while my single-sector SNR is at least 10 in a sector SPOC searched, means the
  pipeline disagrees with me. Trust the pipeline. The signal is not a candidate.

## Outcome

- **Candidate:** passes D1 to D5, fails no vetting test, and does not conflict with the pipeline.
  Then run the record checks of Step 3 of the guide.
- **Flagged:** a candidate with one or more flags. Report it with the flags.
- **Rejected:** everything else, with the rule that rejected it.

## Pass marks for the method

Set now, before any test is run.

- Known planets: at least 90% of those with expected SNR of 10 or more recovered at the right period
  and passing D1 to D5 and all fail tests.
- Inverted light curves: at most 1% of stars give a signal that passes D1 to D4.
- Injections: report recovery against SNR. No pass mark.
- Known false positives: report the share each test catches. No pass mark, since many were found
  by ground follow-up that this data cannot repeat.

If the method misses a pass mark, I will fix it, log the change below, and run all tests again
before the search.

## Changes

All three changes below were made on 2026-12-14, after the first known-planet run. That run passed
15 of 26 known planets with expected SNR of 10 or more (58%), against a pass mark of 90%. The
search sample was not looked at. The pass marks did not change.

1. **Ephemeris fit.** The period came straight from the BLS grid, whose step is about 0.0007 days
   for one sector. Predicted transits drifted out of the hold-out window, for example TOI-1771.01
   by 0.06 days. Now a trapezoid is fitted to all transits at once, for period, epoch, depth,
   duration and ingress. Every measurement uses the fitted values. The timing error for the
   prediction test comes from the fit covariance, multiplied by beta (at least 1). It replaces the
   Carter et al. 2008 estimate, which was 3 to 4 times too small.
2. **Period doubling.** TOI-892.01 and TOI-198.01 were found at half their period. When the
   odd-even test fails and one parity shows no transit (below 3 sigma) while the other shows one
   (3 sigma or more), the period is doubled and the signal is fitted and measured again.
3. **Hold-out depth.** Bright, deep planets showed depths that differ between sectors by 2% or
   more, which is several sigma. Crowding corrections and apertures change between sectors. The
   depth comparison now adds 5% of the depth to the error, in quadrature.

Changes 4 and 5 were made on 2026-12-14, after the second known-planet run, which passed 17 of 26
(65%). Per-transit depths of real planets scattered more than the noise model allows (chi-square
p as low as 1e-70 for TOI-159.01). Six real planets failed odd-even at 3.1 to 5.5 sigma. The
hold-out transit of TOI-744.01 came about 0.8 hours early, outside the ±0.37 hour timing error.

4. **Odd-even errors.** Each parity's depth error is now the larger of the noise-model error and
   the measured scatter of its per-transit depths divided by the square root of their number.
5. **Timing errors.** Each transit time is fitted on its own, with the shape fixed, and a line is
   fitted through the times. The period and epoch errors are now the larger of the fit covariance
   (times beta) and the scatter about that line. This needs at least 3 transits.

Change 6 was made on 2026-12-14, after the third known-planet run, which passed 21 of 26 (81%).

6. **Hold-out window.** The prediction test allows a timing error up to a quarter of the duration,
   but measured the hold-out depth at the predicted time only. An allowed offset then cut the
   depth by 10% to 25% and failed the depth comparison (TOI-5963.01 and TOI-744.01, whose periods
   are within 1.4 sigma of the catalogue). The hold-out box may now move within ±3 timing-error
   sigma of the predicted time, in steps of one cadence. The window is set from the search data
   alone.

After change 6, no more changes are made to fit the known-planet sample, whatever the result,
since further changes would fit these 30 planets and not the method.

Changes 7 to 9 were made on 2026-12-14, after the first inverted-light-curve run. That run gave
false alarms passing D1 to D4 on 69 of 300 stars (23%), against a pass mark of at most 1%. Nearly
all had periods of 0.5 to 1 day and durations near half the period. They were smooth stellar
variability, turned upside down. The search results were not looked at. With these changes, the
known-planet test passed 23 of 26 (88%), so the method still missed that pass mark before them.

7. **Duration limit.** A transit may last at most 15% of the period (`Q_MAX`), and at most 8
   hours. BLS now runs one duration at a time and drops any duration over the limit, and the
   ephemeris fit has the same bound. A hot Jupiter at 1 day around an F star lasts about 10% of
   its period.
8. **D3b, same-period noise test.** The dip must also be at least 7.1 standard deviations above
   the box depths at all other phases of the same period, in steps of half the duration. The test
   applies when there are at least 6 such boxes. The D3 test compares the dip with other periods,
   which smear periodic variability flat, so it missed this case.
9. **Crash guard.** When masking leaves fewer than 100 points, D3 fails. TIC 279950870 crashed
   the first inverted run that way. Its 0.73-day variability was found on all three passes, and
   the masks removed all its data.

Changes 10 to 13 were made on 2026-12-14, after the second full test round: known planets 23 of
26 (88%), inverted false alarms 26 of 300 (8.7%), and injections levelling off at about 70%
recovery at SNR 16 to 20. Every missed strong injection and most false alarms were on stars with
strong correlated noise (beta 2 to 6.6), from variability the 1-day window left in. Half the
false alarms were on giants. The user chose this retest. The search results were not looked at.

10. **Detrending.** A robust biweight filter (wotan 2.1.2) replaces the Savitzky-Golay filter.
    The window is 3 times the transit duration (Hippke et al. 2019). BLS detrends separately for
    each trial duration. Measurements detrend with the fitted duration, with the transit masked.
11. **Physical duration limit.** A trial duration may not exceed 1.5 times the longest central
    transit the star allows at that period, from its TIC density, with Rp/R* = 0.2. With no TIC
    density, a density of 0.14 g/cm3 (a subgiant) is used. Durations of 1 hour are always allowed.
    Change 7 still applies.
12. **Calibrated threshold.** The inverted light curves of the 300 search stars (set A) are run
    with the threshold at 7.1. The new threshold is the smallest value of 7.1 or more at which at
    most 3 stars (1%) have a signal passing D1 to D4. Each star's statistic is the smallest of its
    red-noise SNR, noise-at-other-times SNR and same-period SNR. The threshold then applies to D2,
    D3 and D3b. It is checked on the inverted light curves of 300 further stars (set B), which
    were not used to set it. The pass mark there is still at most 1%. Results are scored again
    offline at the new threshold, since no other step depends on it, except that TLS is run only
    for signals passing at 7.1, which includes every signal passing at a higher threshold.
13. **Sample cut.** Search, injection and inverted stars must have a TIC radius of 3 solar radii
    or less. Giants are left out, since a planet of 1 Jupiter radius gives a dip of about 20 ppm
    on a star of 20 solar radii. The search list grows from 900 to 2,000 rows, so set B has enough
    stars. The seed keeps the first 900 rows in the same order.

Change 14 was made on 2026-12-14, for speed only, with the user's approval, before any result of
the round with changes 10 to 13 had been scored. A computer restart had stopped that round, and
it is run again from the start.

14. **Period grid for each duration.** Each trial duration gets its own frequency grid, with the
    same rule as before: a shift of at most a third of that duration over the data span. Longer
    durations therefore use coarser grids, which cuts BLS work about 2.5 times. The SDE and the
    periodogram figure use the largest power of any duration, placed on the 1-hour grid.

**Environment, 2026-12-14.** At the user's request the project moved from Python 3.11.15 to
Python 3.14.5, which brings NumPy 2.4.6 to 2.5.5 and SciPy 1.18.1. The other libraries keep the
same versions. On TOI-1062 the periods found were the same to 6 decimals, and other numbers moved
by up to 0.5%. No rule changed. The round with changes 10 to 14, stopped part-way for the switch,
is archived in `results/v4_py311_stopped/`, and every test, the threshold calibration included,
is run again from the start on 3.14.

Code changes for speed that leave every result bit-identical are not logged here as rule
changes. On 2026-12-14 these were a phase index for the sliding-box loops in `measure_signal`,
plain arrays for binning and BLS, and a cache of the detrended data between search passes.
Also on 2026-12-14, after MAST connections hung with no reply: each MAST search and download has
a hard limit of 120 seconds and up to 3 tries, MAST searches are cached on disk, and a star that
errors is run again in list order, with each sample cut to its first valid stars in list order.
Re-running 3 stars with this code gave bit-identical results. A download that fails or is
stopped by the time limit now has its file deleted before the next try, since a cut-off file
was read as corrupt data during a MAST outage on 2026-12-14 (TIC 271366453). From then on, at
most 4 MAST calls run at once across all workers. MAST documents no rate limit, but its query
service is a long-polling job queue, and 18 open queries at a time is heavy use of a shared
archive. On 2026-12-14, during search set 2, a figure failed on a missing secondary-eclipse
depth (TIC 61811148) and its error discarded the star's results. The figure code now handles a
missing value, and a figure failure is recorded without discarding results. No result changed.

## Fresh test (declared 2026-12-14, before it was run)

The method is frozen as it stands after change 14, on Python 3.14.5, with the threshold at 11.0188
from set A. The round with these settings gave: known planets 25 of 28 (89%), set A 3 of 300,
set B 3 of 300. The user chose to make no further change and to measure both marks on sets the
method has never seen. Checks done first: the iterative search masks each found signal before the
next pass (TOI-1730, 0, then 432, then 1,423 points masked), and the missed planets have 2
(TOI-892.01), 3 (TOI-1730.01) and 9 (TOI-755.01) transits in their search sectors.

| Set | Source | Size | Mark |
|---|---|---|---|
| Fresh known planets | `targets_known.csv`, rows after those the first known-planet set used | 30 | At least 90% of those with expected SNR of 10 or more recovered and passing |
| Set C, inverted | `targets_search.csv`, rows after those set B used, same cuts | 300 | At most 1% (3 stars) with a signal passing D1 to D4 |

Recovery is reported as found/total with a 95% Clopper-Pearson interval, for the fresh set and
for both known-planet sets together. The earlier result (25 of 28) is reported beside it. If both
marks pass, the 300-star search runs. If either misses, the search still runs, at the user's
direction, and the miss is stated openly. Nothing is published either way.

## Round after the search: changes 15 to 17 (declared 2026-12-14, before any test of this round)

The fresh test and the search led to these changes. Since changes 15 and 16 come from the search
results and sets A to C, those stars are now design data, not test data. Every test of this round
uses stars the method has never seen.

15. **Not adopted: background rise and per-transit depth disagreement as fail tests.** Proposed
    because TIC 167526213 (search, 14.00 days) passed every fail test and was stopped only by the
    SPOC comparison. Checked first against the known planets that pass at the frozen threshold:
    the two flags fire on 15 of 25 in the earlier set and 17 of 22 in the fresh set, since the
    single-transit error model is too small. As fail tests they would reject about 65% of real
    planets. The user chose to keep both as flags.
16. **TESS orbit systematics.** (a) The data within 0.5 days of the start and end of every data
    segment are removed, in search and hold-out data. A segment ends at any gap over 0.5 days,
    which marks the orbit boundaries and downlinks. Reason: the three strong false transits of
    TIC 167526213 sat 0.11, 0.25 and 0.25 days from a segment edge, with the background up 305
    sigma. 0.5 days is twice the furthest of them and removes about 8% of the data. (b) New
    detection rule D6: a signal whose period is within 7% of 13.7 days, or of a multiple of 13.7
    days, is rejected. Reason: 9 of the 14 inverted false alarms in sets A to C had periods of
    12.8 to 14.6 days. A 5% window covered only 4 of them, a 7% window (12.74 to 14.66 days)
    covers all 9, and the user chose 7%.
17. **New threshold.** The threshold is calibrated again as in change 12, on the inverted light
    curves of a new set D of 300 stars, and checked on a new set E of 300 stars.

### Test sets of this round

| Set | Source | Size | Mark |
|---|---|---|---|
| Known planets C | `targets_known.csv`, rows after known-planet set B | 30 | At least 90% of those with expected SNR of 10 or more recovered and passing |
| Inverted set D | `targets_search.csv`, rows after set C | 300 | Sets the threshold |
| Inverted set E | rows after set D | 300 | At most 1% (3 stars) with a signal passing D1 to D4 and D6 |
| Search set 2 | rows after set E | 300 | The new search |

The target lists grow (known planets to 200 rows, search stars to 4,000 rows) with the same seed,
so all earlier rows keep their place. No false-positive or injection test is run this round.
Recovery and false alarms are reported as found/total with 95% Clopper-Pearson intervals, beside
every earlier round. **After this round no further change is made, whatever the result.** Nothing
is published, pushed or opened as a pull request without the user's go-ahead.
