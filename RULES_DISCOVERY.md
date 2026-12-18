# Discovery search rules

Written 2026-12-15, before any light curve of a calibration, negative, recovery or search set was
looked at. The frozen method (`RULES.md`, changes 1 to 17) is the baseline and does not change. A
rule added or changed here after approval is listed under "Changes" with its date and reason.
`PLAN_DISCOVERY.md` gives the reasons and sources behind these rules.

## Data

- TESS-SPOC FFI light curves from MAST, PDCSAP flux, default quality mask (`ffi.py`). Cleaning and
  the 0.5-day segment edge strip are as in `RULES.md` (change 16).
- Search set: the longest run of consecutive 200-s sectors (56 to 86), at most 13. When two runs
  are equally long, the first is used. A longer run is cut to its first 13 sectors.
- Hold-out: the nearest 200-s sector outside the run, a later one first. If there is none, the
  nearest earlier 10-min sector (27 to 55). The search never sees it.
- A star needs a search run of at least 2 sectors and a hold-out sector.

## Pools

| Pool | Search run | Longest period searched |
|---|---|---|
| A | 2 to 5 sectors | 20 d, or a third of the search span if shorter |
| B | 6 to 13 sectors | 40 d, or a third of the search span if shorter |

## Star lists

- Source: the TESS-SPOC target lists of sectors 27 to 86 (`data/catalogs/tess_spoc/`).
- Left out:
  - Stars with a SPOC 2-minute light curve in any sector 1 to 109
    (`data/catalogs/spoc_2min_tics.npz`).
  - TOIs (`data/catalogs/exofop_toi_2026-12-15.csv`, 8,183 TOIs).
  - CTOIs (`data/catalogs/exofop_ctoi_2026-12-15.csv`, 5,139 CTOIs).
  - Confirmed planets (`data/catalogs/nasa_pscomppars_2026-12-15.csv`, 6,477 planets, column
    `tic_id`).
  - The 80 stars screened in the pilot, which include the 20 pilot stars
    (`results/pilot_ffi.jsonl`).
- Cuts from TIC 8.2 on MAST, in one bulk query of all drawn stars:
  - TESS magnitude 10 to 13.5.
  - TIC radius 3 solar radii or less (change 13). A star with no radius is left out.
  - `disposition` not DUPLICATE or ARTIFACT. The TIC v8.2 release notes give the values as "NULL,
    DUPLICATE (6), ARTIFACT (7), or SPLIT (8)". SPLIT stays in.
- The bulk query uses `Catalogs.query_criteria(catalog="Tic", ID=[...])` in batches. In astroquery
  0.4.12, a list is read as a set of exact values for a discrete column and as a min-max range for
  a numeric one. It is first tested on the 80 pilot stars. If `ID` is read as a range, the cut uses
  one TIC cone query of 2" for each drawn star instead.
- The TOI, CTOI and planet lists are fetched again on the day a candidate is reported.

### Blocks

All blocks are built from catalogues only (target lists, 2-minute list, TOI, CTOI and planet lists,
TIC), before the first set runs. They are written to `results/discovery_blocks.json` with the TIC
IDs of each block. No block changes after that.

- Each pool is shuffled with seed 20261216. Kept stars fill these blocks of 300, in this order:

  | Order | Block | Use |
  |---|---|---|
  | 1 | IA (pool A), IC (pool B) | Inverted, sets the threshold |
  | 2 | IB, ID | Inverted, checks the threshold |
  | 3 | INJ-A, INJ-B | Injections |
  | 4 | IA-r, IC-r | Reserved. Sets the threshold again after a change round |
  | 5 | IB-r, ID-r | Reserved. Checks it again after a change round |
  | 6 | INJ-A-r, INJ-B-r | Reserved. Injections after a change round |
  | 7 | SEARCH-A, SEARCH-B | Search |

- The EB set and the known planets have their own lists, each shuffled with seed 20261216: EB then
  EB-r (300 each), and K then K-r (the known planets of each pool split in two halves in shuffled
  order, at most 30 in each half).
- A reserved block is used only after a change round. If no change round happens, it is never run.
- A star that fails to load after the retries of `run.py` is reported as an error. It is not
  replaced, so no block borrows stars from another.

## Detrending, search and detection

As in `RULES.md` with changes 1 to 16, with two differences:

- The longest period searched is set by the pool (table above).
- D2, D3 and D3b use the pool's threshold (next section), not 11.8735.

Rule D6 rejects periods within 7% of 13.7 d or a multiple. In pool B this also rejects 25.48 to
29.32 d.

## Thresholds

The procedure of change 12, once for each pool.

1. Run the inverted light curves of block IA (pool A) or IC (pool B) with the threshold at 7.1.
2. Each star's statistic is the smallest of the red-noise SNR, the noise-at-other-times SNR and the
   same-period SNR of its signals that pass the rules that do not depend on the threshold (D1, D4,
   D6 and the depth test of D3), as `lib.detection_stat`.
3. The threshold is the smallest value of 7.1 or more at which at most 3 stars (1%) have a signal
   passing.
4. Check it on the inverted light curves of block IB (pool A) or ID (pool B). **Mark: at most 3 of
   300 (1%).** The 95% Clopper-Pearson interval is reported.

TLS runs only for signals passing at 7.1, which includes every signal passing at a higher threshold.

## Vetting tests

Each catalogue is downloaded once into `data/catalogs/` with its date before the first set runs. No
test depends on a live service during a run. VizieR queries use the IDIA or CfA server.

**V1, EB catalogues.** Sources:
- the TESS EB catalogue CSV from MAST (Prša et al. 2022)
- Gaia DR3 `vari_eclipsing_binary` (ESA Gaia archive)
- VSX (`B/vsx/vsx`, types beginning with "E")

| Condition | Result |
|---|---|
| A catalogued EB lies within 42" (2 TESS pixels) of the star, and its period matches the signal period within 1% at a factor of 1, 2 or 1/2 | Fail |
| A catalogued EB lies within 42", with no period match or no period | Flag |

**V2, nearby stars.** Source: Gaia DR3 sources within 2.5 arcmin of the star.
- For each neighbour i, compute the depth needed if it were the source: observed depth times F_tot
  over F_i. F_tot is the sum of the G-band fluxes of all Gaia sources within 42" of the star,
  including the star. F_i is the neighbour's G-band flux.
- The neighbour "could make the dip" if that depth is 100% or less.
- Every neighbour within 2.5 arcmin is tested as if all its flux fell in the aperture, so more
  neighbours are counted than can really make the dip.

| Condition | Result |
|---|---|
| A neighbour within 42" could make the dip, and V6 shows a centroid shift of 3 sigma or more | Fail |
| Any other neighbour could make the dip | Flag |

**V3, RUWE.** The Gaia DR3 source matched to the star (nearest within 2") has RUWE above 1.4. Flag.

**V4, odd-even.** As in `RULES.md` (change 4). Fail at 3 sigma or more.

**V5, secondary eclipse.** As in `RULES.md`. Fail at 3 sigma or more and 10% of the primary depth
or more. Flag at 3 sigma or more below 10%.

**V6, centroid.** As in `RULES.md`, from MOM_CENTR1 and MOM_CENTR2. Flag at 3 sigma or more. It
also feeds V2.

**V7, second reduction.** QLP SAP_FLUX in the search sectors, fetched only for signals that pass
detection. Use v02 files where QLP re-issued a sector.
- Detrend as in the search, with the transit masked.
- Measure the box depth at the signal's ephemeris and duration, without a shift.
- The expected QLP SNR is the signal's depth over the QLP depth error.

| Condition | Result |
|---|---|
| The expected QLP SNR is 7 or more, and the QLP SNR is under 3 | Fail |
| The expected QLP SNR is 7 or more, and the depths differ by 3 sigma or more. The error includes 5% of the depth, as in change 3. | Fail |
| The expected QLP SNR is under 7, or there is no QLP light curve | Flag "QLP untestable" |

**V8, hold-out prediction.** As in `RULES.md` (change 6), with the label that names the condition.
"fail" fails. "untestable" is a flag here, and blocks candidate status (see "Candidate").

**V9, SPOC pipeline comparison.**

*What SPOC searched.*
- 2-minute data: every sector.
- TESS-SPOC FFI light curves: each sector from 36. The HLSP page says: "Starting with Sector 36,
  in addition to the light curve and target pixel files for all targets, there are TESS-SPOC FFI
  Data Validation (DV) products".
- Sectors 56 to 69 together, once. The HLSP page says: "The first multi-sector search included all
  targets from Year 5, Sectors 56 - 69".
- FFI searches use transit pulses of 2 to 15 hours (TESS-SPOC HLSP page).

*SPOC's threshold.* Quoted from the Sector 1 data release notes, section 4.2:
- TCEs are found by "targets that exceed the 7.1 σ detection threshold and survive all transit
  consistency checks as described in Twicken et al. (2016)".
- "TESS TCEs require two transits only".

*TCE lists.*
- 2-minute TCEs: `data/catalogs/spoc_tce_all.csv.gz`.
- FFI TCEs: the TESS-SPOC DV download scripts, one for each sector from 36 to 86 plus
  `s0056-s0069`. They name every star with a TCE and its TCE numbers. Periods come from the star's
  DV results file (`dvr.xml`), fetched only for signals that pass detection.

*Review lag of the TOI team.*
- Documented: "TESS data and TOIs generally reach the public via MAST about a month after the end of
  a sector" (Guerrero et al. 2021, ApJS 254, 39, section 7.4, for the Prime Mission).
- Measured on the TOI list of 2026-12-15:
  - 197 TOIs from single-sector SPOC 2-minute TCEs of sectors 56 and later were alerted a median of
    54 days after their sector ended, and 95% within 117 days. Some alert dates come before the
    tagged sector, since a TOI's source tag can change after the alert.
  - **The lag used here is 120 days.** With the TOI list of 2026-12-15, a TCE counts as reviewed
    when the last sector of its search ended on or before 2026-08-17 (sector 106 or earlier).
- Review of SPOC FFI TCEs by the TOI team is not documented.
  - Guerrero et al. 2021 names SPOC 2-minute and QLP FFI TCEs as the sources it vets.
  - Of 2,264 SPOC-detected TOIs on the list of 2026-12-15, only 2 are on a star that had no 2-minute
    data in the sectors of its source tag (`data/catalogs/spoc_2min_tics_by_sector.npz`).
  - So an FFI TCE is never counted as reviewed.
- Not every reviewed TCE gets a human look. "The TOI process triages TCEs from the pipeline of
  record and the community, then vets any TCE with at least one Planet Candidate disposition from
  individual vetting" (Guerrero et al. 2021, Figure 4).

*V9 rule 1, TCE match.* A TCE of the star matches the signal period within 1% at a factor of 1, 2,
3, 1/2 or 1/3, and the star has no TOI.

| Condition | Result |
|---|---|
| The matching TCE is a 2-minute TCE whose last sector ended on or before 2026-08-17 | Fail, "matches a SPOC TCE, not promoted to TOI" |
| The matching TCE is a 2-minute TCE from a later sector | Flag "TCE not yet reviewed" |
| The matching TCE is an FFI TCE | Flag "TCE not yet reviewed" (FFI TCE, review not documented) |

Stars in pools A and B have no 2-minute data, so for them V9 rule 1 never fails. It can only flag.

*V9 rule 2, no TCE where SPOC should have found one.* No TCE of the star matches, and at least one
of the following holds.

- (a) Single sector. A search sector s meets all of these:
  - s is a sector from 36 to 86 in which the star has a TESS-SPOC light curve
  - the signal has at least 2 full transits in s
  - the signal duration is 2 to 15 hours
  - the signal's single-sector SNR in s is 7.1 or more
- (b) Sectors 56 to 69 together. The star has TESS-SPOC light curves in at least 2 sectors from 56
  to 69, and in those sectors together:
  - the signal has at least 2 full transits
  - the signal duration is 2 to 15 hours
  - the signal's SNR is 7.1 or more

  These sectors exclude the hold-out sector. Sectors from 56 to 69 outside the search run are
  fetched only for signals that pass detection. Leaving out the hold-out can only lower this SNR, so
  it can only make V9 fail less often than SPOC's own search would imply.

The SNR in (a) and (b) is the box depth at the signal's ephemeris, measured from those sectors
alone, divided by the red-noise depth error of those sectors (`lib.depth_err`, with their white and
red noise, in-transit points and transits). V9 fails with the reason "no SPOC TCE, though SNR in
sector s (or sectors 56 to 69) is x".

In every other case V9 does not fail. This includes these signals:
- a signal that reaches 7.1 only across sectors outside the 56 to 69 search
- a signal with fewer than 2 transits in each searched sector
- a signal with a duration under 2 hours

Two parts of rule 2 are assumptions, since the sources do not state them:
- **FFI threshold:** The 7.1 σ threshold is stated for SPOC searches of 2-minute data. No source
  states it for the FFI searches.
- **Searched targets:** For single sectors, no source states that every TESS-SPOC light curve is
  searched. A sector counts as searched when the star has a TESS-SPOC light curve there and the
  sector is 36 or later.

**What V9 rule 2 means for candidates.** By V9 rule 2, a candidate can only be a signal below 7.1 in
every single sector that SPOC searched, and below 7.1 across sectors 56 to 69 together, wherever it
has 2 or more transits there and lasts 2 to 15 hours. The cost of that rule on real planets cannot
be measured here:
- An injected transit is not in SPOC's data, so V9 cannot be applied to it.
- The known planets show only how often rule 2 fails planets that some pipeline found. They cannot
  show the cost on planets that SPOC missed, which are the ones this search looks for.

**V10, QLP searched it.** QLP searches stars brighter than Tmag 13.5. Flag "no TOI though QLP
searched this star" when the signal's single-sector SNR is 7.1 or more in at least one sector from
56 to 86. QLP's own thresholds and rejections are not public, so V10 never fails.

The frozen tests also stay: radius over 2 Jupiter radii fails, and V shape, stellar density ratio,
background rise and per-transit depth disagreement are flags.

## Candidate

A signal is a candidate when every point below holds:

1. It passes D1 to D6 at its pool's threshold, with at least 3 full transits in the search set.
2. The hold-out test (V8) is "pass".
3. It passes every fail test (V1, V2, V4, V5, V7, V8, V9, and the radius limit).
4. Every flag has a written reason in its review that the flag does not explain the signal.
5. No TOI, CTOI or confirmed planet on the star or within 42" has the same period or an integer
   multiple, on lists fetched that day.
6. You review its sheet and agree.

So a candidate is always below SPOC's 7.1 threshold where SPOC searched (V9 rule 2).

A candidate is worth a refereed paper, and so a CTOI, when it also has these values:
- a planet radius from the TIC radius
- period, epoch, depth and duration, each with its uncertainty (`P_err`, `t0_err`, `depth_err`,
  `duration_err`)

The review sheet is as in `PLAN_DISCOVERY.md`, section 4.

## Negative set and recovery

**Set EB (negative set).**
- Source: block EB, 300 kept stars from Gaia DR3 `vari_eclipsing_binary`, matched to TIC by position
  within 2", with FFI data only, in either pool. Each needs a Gaia period within the pool's searched
  range and outside the D6 window.
- Run: the full version, with V1 switched off.
- Score: the fraction of stars with a signal that meets points 1 to 5 of "Candidate".
- **Mark: at most 5%**, with the 95% interval reported.

**Known planets.**
- Source: block K. These are TOIs in each pool with TFOPWG disposition CP or KP, no 2-minute data,
  TESS magnitude 10 to 13.5, a catalogue period within the pool's range and outside the D6 window,
  and an expected SNR of 10 or more at the catalogue ephemeris. Block K-r holds the other half. The
  TOI and planet exclusions are off for these blocks.
- Recovered: a signal at the catalogue period (within 1%) that passes D1 to D6 and every fail test.
  V9 rule 1 cannot fail a TOI, so V9 rule 2 is the only part of V9 that this set measures.
- **Mark: 90%**, as in `RULES.md`, with the 95% interval reported.

**Injections.** Block INJ-A or INJ-B, as `inject_b` in `run.py`:
- one transit, log-uniform between 0.7 d and the longest period searched
- in pool B, a second transit uniform between 11 and 40 d
- injected SNR uniform between 4 and 20
- The injected transit is added to the search, hold-out and QLP light curves alike, so V7 and V8
  see it.

Each injection is scored twice:

1. **Detection:** found at the injected period (within 1%) and phase, and passing D1 to D6.
2. **Detection and vetting:** as 1, and passing every fail test except V9 (V1, V2, V4, V5, V7, V8
   and the radius limit). V9 is left out, since an injected transit is not in SPOC's data.

No pass mark. Both scores are reported by period and by injected SNR, with 95% intervals. The D6
windows are reported on their own lines.

## Order and freeze

1. You approve this file. The blocks are then written to `results/discovery_blocks.json`. The code
   for V1 to V10 is written and tested on the pilot stars, for crashes only. Their signals are not
   looked at.
2. Blocks IA, then IC, set the thresholds. Blocks IB and ID check them.
3. Blocks EB, K, INJ-A and INJ-B run next.
4. Every mark is scored before any search block runs.
5. If a mark is missed, one round of changes is allowed. Each change is recorded under "Changes"
   with its date and the result that led to it. The thresholds are then set again on IA-r and IC-r.
   They are checked on IB-r and ID-r. The marks are scored again on EB-r and K-r, and the
   injections on INJ-A-r and INJ-B-r.
6. After that round the method freezes, whatever the result. No further change is made. A bug fix
   that leaves results unchanged is not a change.
7. A block that has been looked at is not used again for scoring.
8. Blocks SEARCH-A and SEARCH-B run last.

## Changes

These changes were made on 2026-12-15, after approval and before any set ran. No pool result had
been seen. They are not the change round of "Order and freeze", which stays available after
calibration.

1. **Known planets may have 2-minute data (2026-12-15).** Blocks K-A, K-A-r, K-B and K-B-r now
   draw TOIs with TFOPWG disposition CP or KP whether or not they have 2-minute data. Only their
   TESS-SPOC FFI light curves are searched. All other block K conditions stay.
   - **Reason:** With the condition "no 2-minute data", every K block was empty. Of 1,291 CP or KP
     TOI stars, 12 have no 2-minute data, and none of the 12 has a search run of 2 or more 200-s
     sectors with a hold-out. The 90% mark could not be measured.
   - The expected SNR of 10 or more needs the light curve, so it is applied when the block is
     scored, as in `RULES.md`.
2. **VSX EBs join the EB set (2026-12-15).** Blocks EB and EB-r now draw from Gaia DR3 eclipsing
   binaries and VSX stars of a type beginning with "E" that have a period, each matched to TIC
   within 2". When both match a star, the Gaia period is used.
   - **Reason:** With Gaia alone, block EB-r held 199 stars, not 300, and pool B had 16 stars in EB.
   - **Result:** EB has 281 pool A and 19 pool B stars. EB-r has 285 pool A and 15 pool B. Pool B
     has only 54 EB stars with a period in range, from both catalogues together.
3. **Blocks rebuilt (2026-12-15).** `results/discovery_blocks.json` was written again with changes
   1 and 2. The first version is kept as `results/discovery_blocks_v1.json`. The 14 pool blocks
   are identical in both.
4. **V9, TCE period unknown (2026-12-15).** The sector 59 DV script lists no results file
   (`dvr.xml`) for 2,254 stars with a TCE. V9 fetches the file by its standard path. If that fails,
   the TCE period is unknown. V9 rule 2 needs "no TCE of the star matches", which cannot then be
   shown. So V9 does not fail the signal, and flags "TCE period unknown (DV results file
   missing)".
   - **Reason:** A missing file must not count as "no TCE".
5. **Finding, no rule change: DV pulse length (2026-12-15).** The DV results file of TIC 935675849
   (sectors 56 to 69, multi-sector FFI search) gives a trial transit pulse of 1.5 hours. The
   TESS-SPOC HLSP page gives 2 hours as the shortest FFI pulse. V9 keeps 2 to 15 hours. That means
   it fails fewer signals than SPOC's real pulse range would allow.
6. **Code, no rule change: catalogue memory (2026-12-15).** The vetting catalogues are written
   once as memory-mapped arrays (`vet.build_context`), which all workers share, and fewer workers
   run.
   - **Reason:** The first crash test was stopped by the system for low memory. Each of its 22
     workers had loaded the full VSX and Gaia EB tables.
7. **Code fix, no rule change: DV file names (2026-12-15).** Single-sector DV results files are
   named with the sector twice, like `-s0070-s0070_tess_v1_dvr.xml`. `vet.ffi_tces` first built
   `-s0070_tess_v1_dvr.xml`, so every single-sector fetch failed and counted as "TCE period
   unknown". The built name now equals the script's name for all 217,983 index rows with a
   results file.
   - **Reason:** Found when testing the DV path on stars with TCEs, before any set ran. The pilot
     crash test was not affected, since none of the 20 pilot stars has an FFI TCE.
8. **Pool B EB stars may have 2-minute data (2026-12-16).** As for block K, Gaia DR3 and VSX EBs
   in pool B may now have 2-minute data. Only their TESS-SPOC FFI light curves are searched. Pool A
   EB stars still have no 2-minute data, and all other EB conditions stay. Only EB and EB-r were
   rebuilt (`blocks.py --eb-only`). The file before this change is kept as
   `results/discovery_blocks_v2.json`. Every other block is identical to it, and the 14 pool
   blocks are identical to the first version.
   - **Reason:** Pool B had only 19 stars in EB and 15 in EB-r, too few for a meaningful score.
     With this change, 255 pool B EB stars have a period in range, and 201 of them have 2-minute
     data.
   - **Result:** EB has 245 pool A and 55 pool B stars, of which 41 have 2-minute data. EB-r has
     248 pool A and 52 pool B stars, of which 36 have 2-minute data.
   - Made before any set ran. It is not the change round of "Order and freeze".

### Change round

This is the one change round of "Order and freeze". It was made on 2026-12-17, after steps 2 and 3
were scored and before any reserved block ran. After it the method freezes.

**Results that led to it.** The known-planet mark was missed in both pools. K-A recovered 10 of 26
planets (38.5%, 95% interval 20.2% to 59.4%), and K-B 12 of 16 (75.0%, 47.6% to 92.7%). V1 failed
16 of the 20 missed planets. In 14 of the 16, a VSX entry of type EP matched, and VSX defines EP as
"Stars showing planetary transits". One VSX entry was of type EA (Kepler-491 b). Two entries came
from the TESS EB catalogue (HAT-P-24 b and TOI-157 b). All other marks were met.

1. **V1, VSX types (2026-12-17).** A VSX entry counts as an eclipsing binary only when a part of
   its type is an EB type, and no part is EP. A part is the text between "+" (AND) and "|" (OR),
   without its subtype after "/" and without the uncertainty mark ":". The EB types are the main
   types E, EA, EB and EW, and the ASAS-3 survey types EC (contact), ED (detached) and ESD
   (semi-detached), as the VSX type page defines them (vsx.aavso.org/index.php?view=about.vartypes).
   - Of 2,722,268 VSX rows, 2,634,493 stay. Left out are EP (planetary transit), ELL (rotating
     ellipsoidal variable, 85,899 rows), EXOR (eruptive star, 81), E-DO (disk occultation, 36), and
     4 rows of types not on the VSX page (ECL and EA-BLEND). In all, 1,755 rows have an EP part,
     and 4 of them also have an EA part, like EA+EP.
   - Code: `catalogs.vsx_is_eb`. The V1 arrays are in `data/catalogs/vet_context_2026-12-15_round`.
     All other arrays there equal those of the earlier folder, which is kept.
   - Check on the old K blocks: with this rule, V1 passes 13 of the 16 planets it failed, and none
     of the 13 has another fail. The 3 that still fail are Kepler-491 b (VSX type EA), HAT-P-24 b
     and TOI-157 b (TESS EB catalogue).
   - Blocks EB and EB-r were drawn with the earlier rule (a VSX type beginning with "E"). They are
     not rebuilt. No star in EB or EB-r has a nearest VSX entry of type EP. In EB-r, 4 stars have
     a nearest VSX entry of type ELL or ELL:, which this rule does not count as an EB.
2. **Finding: the TESS EB catalogue lists two known planets (2026-12-17).** The TESS EB catalogue
   (`tess_ebs_2026-12-15.csv`) lists TIC 440777904 at 3.356504 d and TIC 140691463 at 2.084539 d.
   These are HAT-P-24 b (TOI-511.01, KP, 3.355244 d) and TOI-157 b (TOI-157.01, CP, 2.084543 d).
   Neither entry has a secondary eclipse.
   - **Decision (2026-12-17), before K-A-r and K-B-r ran:** no rule change. A TESS EB catalogue
     match at the signal period still fails V1.
   - **Reason:** The search pools hold no TOI stars, so an exemption for CP or KP planets could
     change only the K score, never a search result. Without it, K-r shows the cost a new planet
     listed in the catalogue would pay in the search.

3. **Scope of the re-score (2026-12-17).** Only the blocks that V1 can affect are scored again,
   which are K-A-r, K-B-r, INJ-A-r and INJ-B-r (both injection scores). Blocks IA-r, IB-r, IC-r,
   ID-r and EB-r do not run. The thresholds stay 10.4975 (pool A) and 10.8097 (pool B), and the
   results of IB, ID and EB stand. This replaces the part of "Order and freeze", step 5, that sets
   the thresholds again and scores EB-r.
   - **Thresholds and false-alarm checks use detection rules only.** An inverted block runs no
     vetting test. Its job returns the signals of `lib.analyse` and stops (`discover.py:106`). The
     threshold is set from `lib.detection_stat` alone (`discover.py:230`), and the IB and ID check
     counts `lib.detection_verdict` alone (`discover.py:249`). Both functions read only the D1 to
     D6 numbers of a signal (`lib.py:749` and `lib.py:767`). `lib.py` does not import `vet` or
     read the vetting catalogues.
   - **The EB set runs with V1 off.** Block EB calls the vetting with `skip=("V1",)`
     (`discover.py:112`), and `vet.vet` runs V1 only when it is not skipped (`vet.py:396`). The EB
     catalogues are read only inside `vet.v1` (`vet.py:175`).
   - **IA-r was started and then stopped.** The first plan of this round started IA-r at
     05:42:28. It was stopped at about 05:46, when 103 of its 300 stars were written, 1 of them an
     error (HTTP 404, TIC 97407105). The file is kept as
     `results/discovery_round/IA-r_stopped.jsonl`. It is not used for any threshold or score, and
     IA-r is not used again for scoring.

The reserved blocks run with `discover.py --change-round`, which writes to
`results/discovery_round/`. The results of steps 2 and 3 stay in `results/discovery/`. The two
threshold files of step 2 are copied unchanged into `results/discovery_round/`, where the
`--change-round` runs read them.

**Result of the change round (2026-12-17).** The run ended at 13:33. With the thresholds of step 2:

- K-A-r: 16 of 24 planets recovered (66.7%, 44.7% to 84.4%), 6 below an expected SNR of 10.
  Mark missed.
- K-B-r: 11 of 17 (64.7%, 38.3% to 85.8%), 2 below an expected SNR of 10. Mark missed.
- V1 failed 7 of the 14 missed planets. Five matches come from the TESS EB catalogue: TrES-2 b,
  WASP-126 b, TOI-216 c, TOI-150 b and TOI-1248 b. Two come from VSX entries of EB type:
  Kepler-471 b (EA, at twice the planet period) and Kepler-63 b (E).
- INJ-A-r, outside the D6 windows: score 1 130 of 290 (44.8%), score 2 118 of 290 (40.7%).
- INJ-B-r, outside the D6 windows: score 1 208 of 523 (39.8%), score 2 178 of 523 (34.0%).
- Errors: 1 star of INJ-A-r (TIC 408745022, HTTP 404). In INJ-B-r, 24 stars failed in the first
  pass on MAST "Request failed" replies, and all 24 ran in the second pass.

**The method is frozen as of 2026-12-17.** No further change is made, whatever the result.

### Search with a missed mark

**Decision (2026-12-17), before SEARCH-A and SEARCH-B ran.** The known-planet mark of 90% was
missed after the change round. K-A-r recovered 16 of 24 planets (66.7%, 95% interval 44.7% to
84.4%), and K-B-r 11 of 17 (64.7%, 38.3% to 85.8%). No rule in this file stops the search when a
mark is missed. "Order and freeze" freezes the method "whatever the result" and runs SEARCH-A and
SEARCH-B last. The search runs with the frozen method, and every report of its results discloses
this completeness.

- **The K blocks were too small to prove 90%, even at a perfect score.** With all planets
  recovered, the lower 95% bound would be 85.8% for K-A-r (24 planets) and 80.5% for K-B-r (17
  planets). The same held for K-A (26 planets, 86.8%) and K-B (16 planets, 79.4%). A block needs
  at least 36 planets before a perfect score proves 90%.
- The search blocks run with `discover.py` without `--change-round`. They use the thresholds in
  `results/discovery/` (10.4975 and 10.8097) and the V1 catalogues of the change round
  (`data/catalogs/vet_context_2026-12-15_round`), and write to `results/discovery/`.
