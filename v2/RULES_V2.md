# Search rules, version 2

*The wording was edited for publication on 2026-12-26. No rule, number or dated change was altered. Working notes were left out, and so was one planned step of "Reporting a candidate", a private message to the NEMESIS II authors, since there is no candidate. Line numbers and SHA-256 hashes, here and in the code, are those of the original files. The bug log, the code review and the audit notes that this file mentions are not in this repository.*

**Approved by the author on 2026-12-19, SHA-256 16bde201a8c1a767f631a000708cd5a09407b481c85d3951d3112dbe78ac38af. Later changes are under "Changes".**
It includes the author's decisions of 2026-12-19.
The v1 rules (`RULES_DISCOVERY.md`, frozen 2026-12-17) stay frozen. A rule not changed here is as in v1.

## Data

- TESS-SPOC FFI light curves from MAST, PDCSAP flux, default quality mask. SAP flux, QUALITY, the
  centroid columns and the target pixel files are also read.
- Search set: the longest run of consecutive 200-s sectors (56 to 86), at most 13. Ties take the
  first run.
- Hold-out: as in v1. The search never sees it.
- A star needs a search run of at least 2 sectors and a hold-out sector.
- Longest period searched: the smaller of 40 d and a third of the search span. Shortest: 0.5 d.

## Star list

- Source: the TESS-SPOC target lists of sectors 27 to 86. No Kepler or K2 data, and no search of
  Gaia photometry, is used in v2.
- Kept: TIC Teff under 3,900 K and TIC radius under 0.7 solar radii, from one bulk TIC query.
  `disposition` not DUPLICATE or ARTIFACT. No Tmag cut beyond the TESS-SPOC selection, which takes
  stars fainter than Tmag 13.5 only when they have H of 10 or brighter or lie within 100 pc
  (Caldwell et al. 2020).
- Left out:
  - stars with a SPOC 2-minute light curve in any sector
  - TOIs, CTOIs and confirmed planets, on lists fetched the day the blocks are built
  - every star in any v1 block (`results/discovery_blocks*.json`), v1 target list
    (`targets_*.csv`) or the v1 pilot

## Blocks

Built from catalogues only, before any set runs, with seed 20261219. Written once to
`results/v2_blocks.json`. No block changes after that.

| Order | Block | Size | Use |
|---|---|---|---|
| 1 | IA | 600 | Inverted, sets the threshold |
| 2 | IB | 600 | Inverted, checks the threshold |
| 3 | INJ | 600 | Injections, 2 per star in separate runs |
| 4 | I-r | 1,200 | Reserved. After a change round, 600 set the threshold again and 600 check it |
| 5 | INJ-r | 600 | Reserved. Injections after a change round |
| 6 | SEARCH | the rest | Search, run in batches of 1,000 in rank order |

- Blocks 1 to 5 are drawn at random, stratified by search-run length (2, 3 to 5, 6 or more
  sectors), in proportion to the star list.
- SEARCH is ranked by the length of the search run, longest first, then by the number of
  TESS-SPOC sectors from 27 to 86, most first, then by the shuffled order.
- False alarms and injection scores are reported for each run-length bin. Each SEARCH batch reports
  the run lengths it holds.

- **K and K-r.** Fresh known planets: TOIs with TFOPWG disposition CP or KP, a 200-s TESS-SPOC run
  of 2 or more, a hold-out sector and a period from 0.5 d to the longest period searched. None may
  be in a v1 block or target list. Any star type, with or without 2-minute data (v1 change 1). The
  list is split in two in shuffled order, with the M dwarf hosts split evenly. The TOI and planet
  exclusions are off for these blocks.
- **Recovered**, in K and K-r: a signal at the catalogue period (within 1%) that passes D1 to D4
  and D7 and every fail test except KO.
- **KO is off** in K, K-r, EB and EB-r. Their stars are known objects by construction, so KO would
  end every one as Known. V1 is also off in EB and EB-r.
- **EB and EB-r.** 300 each, Gaia DR3 `vari_eclipsing_binary` and VSX EBs (`catalogs.vsx_is_eb`)
  matched to TIC within 2", with a period in range. None may be in v1's EB or EB-r.
- **Injections, INJ and INJ-r.** Each star gets 2 injections, in separate runs. Each has a period
  log-uniform from 0.5 d to the longest period searched, an injected SNR uniform from 4 to 20, an
  impact parameter uniform from 0 to 0.9, and the duration from TIC density. The injected transit
  goes into the search, hold-out and second-reduction light curves alike, as in v1, so V7 and V8
  see it.
- **Reserved blocks.** If a change round runs, I-r, INJ-r, K-r and EB-r are used for it and are
  then spent. If no change round is needed, I-r and INJ-r join SEARCH at the end, ranked by the
  same rule, since no one has looked at them. K-r and EB-r never join SEARCH.
- A star that fails to load after the retries is reported as an error and is not replaced.

## Systematics and flattening

Each step has an ID, L1 to L4.

1. **L1.** Clean as in v1, with the default quality mask. Remove 0.5 d at each end of each
   segment (v1 change 16).
2. **L2.** In each orbit, fit a linear model with `lightkurve.correctors.RegressionCorrector`:
   - an offset
   - a step at each group of cadences flagged in QUALITY bit 32 (momentum dump)
   - decaying exponentials at the orbit start, with time scales of 0.1, 0.3 and 1 d

   Divide the flux by the model. After a signal is found, fit again with its transits masked.
3. **L3.** Flatten with wotan biweight. The window is 3 times the longest central-transit T14 at the
   longest period searched, from TIC density (v1 change 11 default when missing), and at least
   0.5 d. `break_tolerance` 0.5 d.
4. **L4.** Bin to 10 minutes for the search only. Every measurement uses the unbinned data.

## Search

- TLS (transitleastsquares 2.3.0) on the flattened curve. The stellar radius and mass come from the
  TIC, with ranges fixed before any block runs. Oversampling factor 5.
- The longest duration allowed is 1.5 times the central-transit limit for TIC density
  (v1 change 11). There is no fixed cap in hours.
- Take the strongest peak. Mask its transits, fit and flatten again with them masked, and search
  again. At most 3 signals.

## Detection rules

| Rule | Test |
|---|---|
| D1 | At least 3 transits, each with at least half its points present |
| D2 | Red-noise SNR at or above the threshold (v1 `lib.measure_signal`) |
| D3 | Noise-at-other-times SNR at or above the threshold, and depth above every null depth |
| D3b | Same-period SNR at or above the threshold, where there are at least 6 boxes |
| D4 | No single transit gives more than half of the signal |
| D7 | Fewer than half of the transits fall within T14/2 plus 0.25 d of a momentum dump or a segment edge |

D5 (TLS confirms BLS) and D6 (period blank near 13.7 d) are removed.

## Threshold

1. Run block IA inverted, with the threshold at 7.1.
2. Each star's statistic is the smallest of its D2, D3 and D3b SNRs, among signals that pass D1,
   D4, D7 and the depth part of D3.
3. The threshold is the lowest value of 7.1 or more at which at most 3 of 600 stars (0.5%) have a
   signal that passes.
4. Check on IB. **Mark M1: at most 3 of 600**, with the 95% interval reported, and the count reported
   by run length and in the old D6 windows.
5. The threshold comes from these detection rules alone. LEO's results in IA and IB never change it.

## Vetting

The tests run in this order for every signal that passes detection. Every test runs. A result can
be pass, flag, fail or UNAVAILABLE.

The inverted blocks (IA, IB and I-r) run no vetting test. Only LEO runs on their signals that pass
detection.

| Test | Fail | Flag |
|---|---|---|
| RV, Gaia DR4 epoch velocities | K at the transit phase above the K of a 13 Jupiter mass companion at 3 sigma, p under 0.001 | No DR4 epochs for the star (NO DATA), or any other K at 3 sigma |
| NSS, Gaia DR4 non-single-star solutions | | Any solution for the target in `gaiadr4.nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro` or `nss_multiple_orbits`, with its type and period on the sheet |
| V1, EB catalogues within 42": the TESS EB catalogue, Gaia DR3 and DR4 `vari_eclipsing_binary`, and the VSX EB types of `catalogs.vsx_is_eb` | A period match at 1, 2 or 1/2, with V4 or V5 failing, or with a phase 0.5 dip of a different depth at 3 sigma at the catalogue period | Any match without that support |
| B1, difference image | The difference centroid is 3 sigma or more off the target, and a neighbour lies within 1 sigma of it | Untestable (no pixel data or too few transits) |
| B2, ephemeris match (Coughlin et al. 2014) | A match within 10' at ratio 1, 2, 1/2, 3, 1/3, 3/2 or 2/3 to an EB or variable with a period in the TESS EB catalogue, Gaia DR3 `vari_eclipsing_binary`, VSX, ZTF periodic variables (Chen et al. 2020) or ASAS-SN variables, to an FP TOI, or to another v2 signal. Only other sources count: a different Gaia source from the target, or an entry more than 2" from it. The target's own EB entries are left to V1, and its own TOIs to KO. | |
| B3, neighbour flux budget | A Gaia DR3 neighbour within 42" could make the dip, and B1 does not rule it out | Same, for a neighbour from 42" to 2.5' |
| V3, RUWE | | Above 1.4 |
| V4, odd-even | 3 sigma or more | |
| V5, secondary | 3 sigma or more and 10% of the primary depth or more | Any other at 3 sigma |
| V6, centroid columns | | 3 sigma or more |
| V7, second reduction | QLP SAP, or separate photometry with an aperture one pixel larger, misses the transit at 3 sigma where the expected SNR is 7 or more | Expected SNR under 7 |
| DV, depth variation | | Per-transit depths disagree at p under 0.001 in both PDCSAP and SAP |
| V8, hold-out | Where the expected hold-out SNR is 5 or more and the timing error is under a quarter of the duration (v1 change 6): the hold-out misses the transit (under 3 sigma) or its depth differs by 3 sigma or more | Untestable, which blocks candidate status |
| V9, SPOC TCEs (v1 rules 1 and 2) | Rule 1: a matching 2-minute TCE older than the 120-day review lag, and no TOI. Rule 2: no matching TCE, though the signal reaches SNR 7.1 in a sector that SPOC searched, or across sectors 56 to 69, with 2 or more transits and a duration of 2 to 15 h. The DV index is fetched the day the blocks are built. | A TCE not yet reviewed, an FFI TCE, or a TCE period unknown |
| V10, QLP searched it | | Tmag brighter than 13.5, no TOI, and a single-sector SNR of 7.1 or more in a sector from 56 to 86 |
| KO, known object | Same period within 1%, or an integer multiple of it within 1%, as a TOI, CTOI, confirmed planet, Skydex entry, SIMBAD or VSX object, NEMESIS II candidate (Feliz et al., arXiv 2611.21758, Table 3), Gillis, Cloutier and Pass 2026 candidate (AJ, arXiv 2602.23364, Table 8), Gaia DR4 transit candidate (`gaiadr4.vari_planetary_transit`, arXiv 2612.03385) or Gaia DR4 exoplanet candidate (`gaiadr4.gaia_exoplanet_candidates`, arXiv 2612.15775), within 42". A table with no epoch is matched by period alone. A KO fail ends as Known, not Rejected. | Any other match. "NEMESIS II full table not public on <date>" on every candidate (see below). |
| R1, radius | Planet radius from depth and TIC radius above 2 Jupiter radii | |
| R2, stellar density | | Transit density over TIC density outside 0.2 to 5 |
| R3, V shape | | Ingress over 40% of the total duration |
| R4, background | | SAP_BKG rises by 5 sigma or more during a transit |

Network rules: every call has a timeout, bounded retries with backoff, a mirror where one exists,
and a saved reply. A test that cannot reach its service is UNAVAILABLE. A test whose service
answers that it holds no data for the star is NO DATA, which is a flag. The command
`retry-unavailable` runs it again later.

**NEMESIS II and the CTOI list.** On 2026-12-19 no CTOI cites NEMESIS II (arXiv 2611.21758), and
none of its 10 printed candidates is a CTOI. The 24 CTOIs from NEMESIS I (arXiv 2103.05647) are
covered by the CTOI match. The flag "NEMESIS II full table not public on <date>" stays on every
candidate until the full table is public, every NEMESIS II candidate is on the CTOI list, or the
NEMESIS II authors answer in writing for that star. Then KO checks the star like the other
catalogues. The flag does not hold a candidate back (see "Reporting a candidate").

## TRICERATOPS (TR), the last step

- TR runs automatically on every signal that meets C1 to C3 and C5, before the C4 review, so the
  review sees its result.
- It calls TRICERATOPS unchanged, in its own environment (`vetters/triceratops/`, Python 3.12.13,
  triceratops 1.1.0, `uv.lock`).
- Its FPP and NFPP are reported next to the candidate as information. They never pass or fail a
  signal, and no threshold on them is a rule.
- Each candidate report records the TRICERATOPS version. If TR cannot run, the report says
  UNAVAILABLE, and the signal stays Flagged until TR has run (C6).
- astro-hunt, ExoMiner and other machine-learning rankers are not used.

## LEO-vetter (LEO), the second opinion

- LEO is an independent second tool (Kunimoto et al. 2025, AJ 170, 280).
- It runs on every signal that passes detection, in every block: IA, IB, K, EB, INJ, their
  reserved blocks, and SEARCH.
- In IA and IB it runs on the signals that pass detection at the threshold that IA sets. So its
  false-alarm rate on noise is measured on these stars. Its results there never change the threshold,
  which IA sets from the detection rules alone (Threshold, step 5).
- It calls LEO-vetter unchanged, in its own environment (`vetters/leo/`, Python 3.13.13,
  leo-vetter 1.2.0, pandas 2.3.3, `uv.lock`). It gets the flattened light curve, the ephemeris
  and the TIC stellar values, and runs its flux tests only.
- Its FA and FP results and its metrics are recorded. They never pass or fail a signal.
- **Agreement.** Each block reports a table of the outcome against LEO's result (planet
  candidate, FA or FP), with counts. Every report gives these tables.
- On a signal that meets C1 to C3 and C5, a LEO result of FA or FP needs a written reason at C4.
- Each candidate report records the LEO-vetter version. If LEO cannot run, the report says
  UNAVAILABLE, and the signal's status does not change.

## Candidate

A signal is a candidate when every point holds:

1. **C1.** It passes D1 to D4 and D7 at the threshold.
2. **C2.** V8 is "pass".
3. **C3.** It passes every fail test, and none of them is UNAVAILABLE.
4. **C4.** Every flag has a written reason in its review that the flag does not explain the signal.
   Where LEO gives FA or FP, the review also gives a written reason why the verdict stands.
5. **C5.** It passes KO on lists fetched that day. For NEMESIS II, until its full table is public,
   KO checks the 10 printed rows.
6. **C6.** TR has run, and the author reviews its sheet and agrees.

## Reporting a candidate

Every step below needs the author's go.

1. SEARCH ends, and the author reviews every candidate (C6).
2. The new public repository is made. A fresh clone of it rebuilds every number of the report,
   and `check_finding.py` runs on the exact Skydex file that is committed.
3. All v2 planet candidates go in ONE batch Skydex entry, as Skydex's guide asks for candidates
   from one sweep (`report-astro-discovery.md`, line 209). The author approves
   its title. A single candidate gets a normal entry. The entry links the repository at a pinned
   commit, with `reported_to: "not yet"` (guide, line 11).
4. While the full NEMESIS II table is not public, the entry states the open check in these
   words: "NEMESIS II full table not public on <date>; checked against its 10 printed rows."
5. When the full table arrives, the entry is updated, not replaced. A star not on their
   list stays as it is, and its open check is closed. A star on their list becomes an independent
   recovery that credits NEMESIS II with the earlier detection.

The repository is not updated after each SEARCH batch.

## Outcomes

Each signal ends with one outcome.

| Outcome | When |
|---|---|
| Known | It passes detection (C1) and fails KO, in vetting or at C5, whatever its other tests show. The known object and every other result are recorded. |
| Rejected | It fails a detection rule (C1) or a fail test other than KO, or the author does not agree at C6. The author's reason is recorded. |
| Unavailable | Not Known, no fail, but a fail test is UNAVAILABLE. `retry-unavailable` runs it again, and the outcome is worked out again. |
| Flagged | No fail and nothing UNAVAILABLE, but V8 is untestable, a flag or a LEO disagreement has no written reason yet, or TR has not run yet |
| Candidate | C1 to C6 hold |

## Eclipsing-binary lists

SEARCH signals that look like eclipsing binaries are kept for further work in two lists in
`results/`. Both lists go in the public repository. Any new EBs get their own Skydex entry, separate
from the planet candidates, or a VSX report, later and only with the author's go.

| File | Signals |
|---|---|
| `eb_candidates_on_target.csv` | Pass detection, fail V4, V5 or RV on the target, fail none of B1 to B3, and match no EB catalogue at the signal period or at 2 or 1/2 of it |
| `eb_candidates_neighbour.csv` | Pass detection and fail B1, B2 or B3, with the likely neighbour |

- **EB catalogues checked:** the TESS EB catalogue, Gaia DR3 `vari_eclipsing_binary`, Gaia DR4
  `vari_eclipsing_binary` and the VSX EB types of `catalogs.vsx_is_eb`, within 42".
- **Each row:** TIC ID, Gaia DR3 source ID, P and t0 (BTJD) with their errors, duration, depth with
  its error, the failed tests, and the catalogues checked with their fetch dates.
- **Neighbour rows also give:** the neighbour's Gaia DR3 source ID, its separation, its G
  magnitude, the depth it would need, and any catalogue entry it matches (B2).
- A signal that fails B1 to B3 goes in the neighbour list only, even if it also fails V4, V5 or
  RV.
- V1 fails are not listed here. The full results table records every V1 fail.

## Marks

| ID, mark | Value | Block |
|---|---|---|
| M1, false alarms | At most 3 of 600 (0.5%), measured on the inverted blocks | IB |
| M2, known planets | Point score 90% or more, with the 95% Wilson interval | K |
| M3, EB set | At most 5% meet C1 to C4, with V1 and KO off, and C4 scored as below | EB |
| M4, injections | Score 2 of 80% or more at injected SNR 10 or more | INJ |
| M5, old D6 windows | Score 2 at 12.74 to 14.66 d and 25.48 to 29.32 d within 15 points of the rest, at SNR 10 or more | INJ |

### Scoring C4 in the calibration blocks

C4 is a written review by a person, so it cannot run on hundreds of calibration signals. Each mark
scores it the way that makes the mark harder to meet.

- **M3, EB.** C4 counts as met for every signal: every flag and every LEO disagreement is taken as
  explained. A written review can only remove an EB, never add one, so this gives the most EBs
  that could meet C1 to C4. v1 did the same: its EB score counted points 1, 2, 3 and 5 only. A second
  line, with no mark, gives the count when any flag or LEO disagreement means C4 is not met.
- **M2, K.** C4 does not apply. A planet counts as recovered when it passes detection and every
  fail test except KO (Blocks).
- **M4 and M5, INJ.** C4 does not apply. Score 1 is a signal at the injected period (within 1%)
  and phase that passes detection. Score 2 also passes every fail test except V9 and KO, since the
  injected transit is in no catalogue and no SPOC data, as in v1.
- **Information only.** For K and INJ, each report also gives the share of recovered signals with
  no flag, V8 "pass" and no LEO disagreement. These would meet C4 with no review at all.

The known-planet score of M dwarf hosts and the injection scores by period, SNR and run length are
reported with their intervals and have no mark. Every interval for a mark is the 95% Wilson
interval. The search report gives the number of noise signals that the IB rate predicts for the
stars searched.

## Order and freeze

1. The author approves this file.
2. The code is tested on the v1 pilot stars, for crashes only. TLS ranges are set there by timing
   alone.
3. Before block IA runs, a reviewer who did not write the code checks it against this file, rule
   by rule. Each finding is fixed or answered in writing, in `results/CODE_REVIEW.md`. No block has
   run yet, so these fixes are not the change round.
4. The blocks are written.
5. IA, then IB. Then EB, K and INJ. Every mark is scored before any search block runs.
6. If a mark is missed, one change round is allowed. Each change is recorded with its date and the
   result behind it. The marks are scored again on I-r, INJ-r, K-r and EB-r, which are then spent.
7. The method then freezes, whatever the result. A bug fix that leaves results unchanged is not a
   change.
8. If a mark is still missed after the change round, SEARCH runs, and every report of it
   discloses the completeness. This rule is fixed before any block runs. No tuning on search stars.
9. SEARCH stops only for a bug. A bug is code that does not do what this file says. The fix makes
   the code follow this file and is recorded under "Changes" with its date. Every block the bug
   touched runs again, calibration blocks first. Each bug, its fix and the blocks run again, with
   their results before and after, are logged in `results/BUG_LOG.md`. Results before a fix are
   kept. This is the only case in which a block that has been looked at is scored again.
10. Apart from a bug fix, a block that has been looked at is not used again for scoring.
11. SEARCH runs last, in batches of 1,000, in rank order. If no change round ran, I-r and INJ-r
    follow as the last batches, ranked by the same rule.

## Changes

Changes 1 to 3 were made on 2026-12-19, after audit a.

1. **KO alias matches** (audit a, finding 6).
   - **Old, line 148:** "Same period within 1%, or an integer multiple of it within 1%"
   - **New:** "an alias match counts only for n = 1-10 (P_vsx = n x P_sig or P_sig / n), within 1%
     of P_vsx. A ratio over 10 is not a match."
   - **Reason:** for a ratio of 50 or more, the 1% window is wider than the step between
     integers, so every ratio matches.
2. **INJ pixels and other signals** (audit a, findings 13 and 16).
   - **Old, lines 125 to 126:** "The tests run in this order for every signal that passes
     detection. Every test runs."
   - **Old, lines 286 to 287:** "Score 2 also passes every fail test except V9 and KO, since the
     injected transit is in no catalogue and no SPOC data, as in v1."
   - **Old, lines 181 to 182:** "It runs on every signal that passes detection, in every block:
     IA, IB, K, EB, INJ, their reserved blocks, and SEARCH."
   - **New:** "the injection exists only in the light curve, so B1 and B3 record "not applicable
     (injected into the light curve)" in INJ, and recovery is judged on detection plus the
     light-curve tests. The star's other signals in an INJ run are recorded and not vetted."
   - **Reason:** in INJ, B1 and B3 judge pixels that do not hold the injected transit, and the
     other detected signals get no vetting.
3. **Repeats of one source, and fast rotators** (audit a, item 28 of CODE_REVIEW.md).
   - **Old, lines 96 to 97:** "Take the strongest peak. Mask its transits, fit and flatten again
     with them masked, and search again. At most 3 signals."
   - **Old, lines 85 to 87:** "Flatten with wotan biweight. The window is 3 times the longest
     central-transit T14 at the longest period searched, from TIC density (v1 change 11 default
     when missing), and at least 0.5 d."
   - **New:** "(a) always: a new signal within 1% of an earlier signal's period, or of n or 1/n
     times it for n = 2-3, is the same source. Mask it, and it does not count toward the cap of 3."
     And "at most 6 searches in all".
   - **New:** "Fast rotator (P_rot < 1.5 d): wotan window = max(P_rot/3, 0.1 d), and that star's
     search caps the transit duration at window/3, so no searched transit is cut by the
     detrending. Record the window and the duration cap in the star's record, so K and INJ show
     the duration range lost."
   - **New, the cap and TLS:** "cut the peak's duration to the cap before the ephemeris fit, and
     fit with the lower of the v1 limit and the cap. Record in the star's record that TLS searched
     the full grid and the cap applied after it."
   - **New:** "Every other star is unchanged (0.5 d, full duration grid)", that is the rule of
     lines 85 to 87, "max(0.5 d, 3 x central T14 at the longest period)".
   - **New:** "K: record each K planet's best SNR in the data it has, so the calibration can tell
     "below threshold" (TOI-2267.03, SNR 5.5) from "missed"."
   - **Replaced the same day, before any block ran:** "A fast rotator gets a shorter window: if
     the light curve shows a rotation period under 1.5 d, the wotan window is P_rot/3, but never
     under 3x the longest transit duration searched, and never over 0.5 d. Every other star keeps
     0.5 d." The author's reason: "3x the longest searched duration is ~0.42 d on every star, so the
     fast-rotator window never gets short and TOI-2267.01 drops to SNR 3.8."
   - **Reason:** in CF-K, TIC 459837008 gave three signals of one source near 0.988 d, and neither
     TOI-2267.01 nor TOI-2267.03 was found.
4. **RV against the star's own variation** (CODE_REVIEW.md, item 36). Made on 2026-12-20,
   before any block ran.
   - **Old, line 133, Fail:** "K at the transit phase above the K of a 13 Jupiter mass companion
     at 3 sigma, p under 0.001"
   - **Old, line 133, Flag:** "No DR4 epochs for the star (NO DATA), or any other K at 3 sigma"
   - **New:** "RV fails a signal only if the fitted K at the signal period stands out from the
     star's own variation: K(P_sig) is at least 3 sigma, and larger than the K fitted at 20
     control periods (fixed, log-spaced 0.5-30 d, the signal period and its 2x and 1/2 aliases
     left out) in at least 19 of 20."
   - **New:** "Otherwise, if the velocities still vary (any control K at 3 sigma or more), RV
     records "uninformative (the star varies at many periods)" as a flag, not a fail. Record RUWE
     beside it."
   - **Readings confirmed by the author:** "1. K at the signal period against |K| at each control.
     2. Controls within 1% of P, 2P or P/2 are left out and not refilled; "all but one of those
     left". 3. "Uninformative" replaces only a result that meets the old fail test and does not
     stand out (4.6% vs 0.3% chance flags on 2,000 quiet stars)."
   - **Reason:** in CF-K, RV failed TOI-2267.01, a confirmed planet, since the star's velocities
     vary as much at other periods (RUWE 13.7).
5. **Injections only inside the search grid** (CODE_REVIEW.md, items 26 and 27). Made on
   2026-12-20, before any block ran.
   - **Old, lines 63 to 65:** "Each has a period log-uniform from 0.5 d to the longest period
     searched, an injected SNR uniform from 4 to 20, an impact parameter uniform from 0 to 0.9, and
     the duration from TIC density."
   - **New:** "the INJ draws only inside the search grid"
   - **Grid, from item 27:** "An injection the grid cannot detect by construction (duration above
     0.12 P, the TLS cap, or a period outside the TLS range) must not count as a miss."
   - **Built:** a draw whose duration is longer than TLS searches at its period is drawn again. The
     period is always inside the TLS range, since it is drawn from it. Each injection records its
     redraws.
   - **Reason:** in CF-INJ, an injection at target SNR 18.8 was missed, with T14/P 0.174, above
     the 0.12 that TLS searches.
6. **EB source** (audit b, finding 1). Made on 2026-12-20, before any block ran.
   - **Old, lines 61 and 62:** "300 each, Gaia DR3 `vari_eclipsing_binary` and VSX EBs
     (`catalogs.vsx_is_eb`) matched to TIC within 2", with a period in range."
   - **New:** "Gaia DR3 and VSX EBs of any star type, chosen coolest first: sort the 760 by Teff
     (ascending) and take the 600 coolest for EB and EB-r, split by the seeded draw as the rules
     split the other pairs."
   - **New:** "Every M3 report gives the Teff distribution of its EBs and says M3 mostly measures
     stars hotter than the targets."
   - **Built:** the EBs come from the stars before the TIC cut, which have a search run of 2 or
     more and a hold-out, and no 2-minute data, TOI, CTOI, planet or v1 star. The 760 is the count
     of 2026-12-20, and the build day's lists may change it. An EB on the star list leaves it
     before the calibration draw.
   - **Reason:** "the star list holds 4 EBs, Gaia DR4 none in range"
7. **Approval line** (audit b, open question G). Made on 2026-12-20, before any block ran.
   - **Old, line 1:** "# Search rules, version 2 (DRAFT)"
   - **Old, line 3:** "**Draft of 2026-12-19. Not approved. No v2 block exists and no v2 light curve has
     been looked at.**"
   - **New, line 1:** "# Search rules, version 2"
   - **New, line 3:** "**Approved by the author on 2026-12-19, SHA-256
     16bde201a8c1a767f631a000708cd5a09407b481c85d3951d3112dbe78ac38af. Later changes are under
     "Changes".**"
   - **Reason:** the author approved this file on 2026-12-19, at that hash.
8. **The star's rotation** (author's decision, 2026-12-20, after IA ran and before it was used).
   - **Old, lines 96 to 97, with change 3:** "Take the strongest peak. Mask its transits, fit and
     flatten again with them masked, and search again. At most 3 signals."
   - **New:** "where the light curve gives a rotation period, a signal within 1% of P_rot, or of n x
     P_rot or P_rot / n for n = 2-3, is the rotation. It is masked like a repeat and does not count
     toward the cap of 3."
   - **Reason:** IA's top signal of 2026-12-20 was the star's own rotation (TIC 111750057, P
     0.5928 d against P_rot 0.5929 d). In IA, 41 of 1,763 signals lay at P_rot by this rule, and 4
     of them reached 7.1.
9. **Period doubling within the longest period searched** (a bug, bug 1).
   Fixed on 2026-12-20.
   - **Rule the code broke, line 15:** "Longest period searched: the smaller of 40 d and a third of
     the search span."
   - **Fix:** "double only when 2P is within the star's longest period, else keep P and its
     odd-even fail" (v1 change 2 otherwise unchanged).
10. **A sector whose flux median is zero or less** (bug 2). Fixed on
    2026-12-20.
    - **Rule, lines 77 and 78:** "Clean as in v1, with the default quality mask." L1 divides each
      sector by its median, so a median of zero or less flips the light curve.
    - **Fix:** such a sector is a load error with that reason, so the star is an error, not
      replaced (line 71). In DV, a SAP sector of that kind gives UNAVAILABLE, final, and the star
      goes on.
11. **A rotation peak at the edge of the range** (author's decision, 2026-12-20, after IA's second
    run and before it was used).
    - **Old, change 3:** "Fast rotator (P_rot < 1.5 d)" and change 8: "where the light curve gives
      a rotation period". The rotation search covers 0.1 to 15 d.
    - **New:** "a P_rot within 1% of either end counts as no rotation, for the window and for the
      mask."
    - **Reason:** an edge value is a slow trend, not a rotation. If many stars got one, the rotation
      mask of change 8 would remove signals near 5, 7.5, 15 and 30 d on all of them, the same holes
      across SEARCH. In IA's second run, 2 of 593 stars (TIC 71406327 and TIC 365202250) had a
      P_rot of 15.0 d.


### The change round (rule 6 of "Order and freeze"), 2026-12-21

Marks missed: M2 (K, 31 of 138). INJ stopped at 215 of 600 stars and was not scored. The author
made changes 12 to 16 on 2026-12-21 as the one change round. The marks are scored again on I-r,
INJ-r, K-r and EB-r, which are then spent. The method then freezes.

12. **P_rot measured without the strongest dip** (changes 3 and 8 at the source).
    - **Old, change 8 and lines 85 to 87 with change 3:** P_rot is the Lomb-Scargle peak of the
      search light curves as loaded.
    - **New:** one quick box search first (each sector divided by its median, less a wotan biweight
      trend of 0.5 d, 10-min bins, BLS with the SNR objective, 30,000 periods from 0.5 d to the
      longest period searched, durations 1, 2, 3 and 5 h). Its top signal's in-transit points are
      left out, and P_rot is the Lomb-Scargle peak of what is left, with the same false-alarm and
      edge tests. The fast-rotator window and duration cap of change 3 and the mask of change 8
      use this P_rot.
    - **Built:** "in-transit points" are left out with the mask the search uses for a found
      signal (v1 `mask_scale`: twice the duration, at most half the period). This is the mask the
      estimates below were made with.
    - **Reason:** in K, 37 planets were masked as rotation by a P_rot that came from their own
      transits (TOI 5098.01: with its transits masked, the 1.774-d power falls from 0.0444 to
      0.0004), and 15 of them also got the fast-rotator window. With the box search first, 33 of
      the 37 get a P_rot that is not the transit, and 14 of the 15 lose the fast window. In IA, 78
      of 84 rotation masks stay, TIC 111750057's 6 among them, and the 7 signals lost all lie below
      10.01.
13. **Recheck before a rotation mask** (change 8, a second guard).
    - **New:** "before masking a signal as rotation, mask that signal's in-transit points and
      recompute P_rot; it counts as rotation only if the peak survives (within 1%, same
      false-alarm test)." The recheck uses the light curves of change 12.
    - **Built:** the signal's in-transit points are left out with the same mask as in change 12.
      A signal that fails the recheck is a normal signal, and its record keeps the recheck.
    - **Reason:** the same 37 K planets. The recheck alone unmasks 31 of them. With change 12, 4
      stay masked. In IA, 77 of 84 masks stay with both.
14. **B3 when B1 cannot resolve the neighbour.**
    - **Old, line 138, Fail:** "A Gaia DR3 neighbour within 42" could make the dip, and B1 does not
      rule it out"
    - **New:** "a neighbour that B1 cannot resolve makes B3 a flag ("possible blend", with the
      Gaia ID, separation and depth needed), not a fail. B3 fails only when B1 measures an offset
      toward that neighbour." Reading confirmed by the author: "fail needs a B1 offset of 3 sigma
      or more with the neighbour within 3 sigma of B1's centroid".
    - **Reason:** in K, 9 confirmed planets failed B3 on neighbours 1.7" to 18.6" away that B1
      cannot rule out, since its floor is 3.4" and its errors about 3.4" to 8.4". On the saved
      records, M2 would rise from 31 to 39 of 138, and EB's M3 stays 0 of 300.
15. **V8's period error.**
    - **Old, line 145:** "the timing error is under a quarter of the duration (v1 change 6)",
      with the formal period error of the ephemeris fit.
    - **New:** the timing error uses the formal period error times 2.
    - **Built:** the timing error also sets V8's search for a shifted transit (up to 3 times it),
      as before, so that search widens too.
    - **Reason:** on the 29 K signals at the catalogue period, the gap to the catalogue period
      over the formal error has a median of 1.25, where a true 1-sigma error gives 0.67, and a
      95th percentile of 22. Times 2 brings the median to that of a true error. In K, 4 of the 6
      planets that failed V8 missed the hold-out transit by 2.9 to 17.6 h, 98 to 300 cycles away.
      The TLS peak width (12 to 330 times the formal error) would make every V8 test untestable,
      and a bootstrap of the residuals (0.2 to 2.8 times) does not explain the gaps. The factor is
      measured on K, so K-r gives the fair score.
16. **The injected SNR from the box-mean depth.**
    - **Old, lines 63 to 65:** "an injected SNR uniform from 4 to 20", with the trapezoid's
      flat-bottom depth.
    - **New:** the injected SNR is that of the box-mean depth (the depth times 1 minus the ingress
      fraction), "since the threshold applies to box SNR". "Every M4/M5 report shows both scales,
      box-mean first."
    - **Reason:** in the 215 INJ stars done, the box-mean depth is 0.87 of the flat-bottom depth
      (median), and the pipeline measures the box depth without bias (median ratio 1.00). Of the
      105 losses at injected SNR 10 or more, 62 failed D2 first.

**Not changed (author, 2026-12-21):** the detection rules (D2 included), V8's depth test, B1, B2,
period doubling and the cap of 3.

**Bug fixes with results unchanged (rule 7), 2026-12-21:**

- A block runs on 12 processes, at most 4 stars with a run of 6 sectors or more run at once, and
  each worker is replaced after 8 stars. **Reason:** INJ stopped for low memory on 2026-12-20. A
  worker's private memory grew from 127 to 344 MB over 8 stars, and a 13-sector star alone peaks
  at 687 MB.
- "While a block runs, no other job loads the catalogues."
- RV and NSS keep every earlier attempt on a batch rerun (bug 4).

**Bug fixes 5 and 6 (rule 9), 2026-12-21, code 13dad3e7** (d1b3f771 before). Each changes only
the stars that ended in an error. The 14 stars of the scheduler check give byte-identical records
before and after, apart from run times.

- **Bug 5.** When the masks of the signals found leave no point, or leave the L2 regression too
  few points to solve, the search stops there. The signals found before the stop are kept and
  vetted, each on its own light curve. The star's record gives the reason, "stopped: too few
  points after masks", and the SEARCH summary and the post count these stops. The masking is not
  changed.
- **Bug 6.** Where V7's own photometry has a sector median of zero or less, V7 is UNAVAILABLE
  (final), the same as change 10 does for DV.

**Bug fix 7 (rule 9), 2026-12-22, code e9ef1eae** (13dad3e7 before). Every Gaia source ID is read as
text, never as a number. Before, an ID read from a table of numbers only was rounded to float64. So
a target's own catalogue entries, the DR4 source of RV and NSS, and neighbours that shared a rounded
ID in B1 and B3 could be wrong. Applied to the final blocks (EB-r, K-r, INJ-r, SEARCH) from saved
Gaia replies, with no new Gaia call. EB, K and INJ are superseded and not run again.

**Bug fix 8 (rule 9), 2026-12-25, code 51babdd6** (e9ef1eae before). B2 tests only the 7 period
ratios of line 137. Before, it also tested the nearest whole-number ratio, like 4 or 45. The extra
ratios could only add a B2 fail. No B2 result of EB-r, K-r, INJ-r or SEARCH changes, so no block runs
again. In K (superseded), TIC 86396382 at 13.19 d would go from B2 fail to pass, and stays Rejected.
B2 also uses Gaia DR4 vari_eclipsing_binary (author's decision, 2026-12-19). Line 137 does not name it. No B2 fail rests on it alone.
