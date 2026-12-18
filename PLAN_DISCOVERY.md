# Plan: discovery version

Written 2026-12-15. Plan only. Nothing in it has been run. **`RULES_DISCOVERY.md`, approved and
fixed on 2026-12-15, governs.** This plan gives the reasons and sources. Where the two differ, the
rules apply.

The frozen method (`RULES.md`, changes 1 to 17) stays the baseline. This plan describes a new
version for finding new candidates. Its rules are written down before any of its light curves are
looked at, in the same way as `RULES.md`. Facts that come from outside sources carry the source.
Facts marked "not verified" must be checked before the step that uses them. The five items marked
in the first version were checked on 2026-12-15 (section 7).

## 0. A fact that changes the goal

ExoFOP accepts a community candidate (CTOI) only after it is published:

- "ExoFOP will only allow upload of Community Candidates accepted and published in the refereed
  literature." The paper URL is a required field
  (https://exofop.ipac.caltech.edu/tess/candidate_help.php, read 2026-12-15).
- An RNAAS note counts only if the detection and vetting method was published before in a refereed
  journal. RNAAS no longer accepts notes that "use open data and standard, open source, tools to
  find transits" (same page).
- An upload also needs an ExoFOP account and an approved "Published Candidate Upload Request".

So a candidate from this project cannot go to ExoFOP directly. It needs a refereed paper first.
Section 4 defines a candidate that would be worth that paper. Whether to write one is your decision.

## 1. Targets

### Light curves

**Primary: TESS-SPOC FFI light curves** (HLSP `tess-spoc`, lightkurve `author="TESS-SPOC"`).

- Same file format as the SPOC 2-minute files (Caldwell et al. 2020). They have PDCSAP_FLUX,
  SAP_BKG, MOM_CENTR1/2, QUALITY and the CROWDSAP keyword (SPOC data products document, Rev F,
  Table 13). So `lib.load_star`, the centroid test, the background test and the radius test work
  without new readers.
- Field stars to Tmag 13.5, up to 10,000 targets per CCD (https://archive.stsci.edu/hlsp/tess-spoc).
- Sectors 1 to 86 on MAST (page updated 2026-11-11).
- Cadence is 30 min in sectors 1 to 26, 10 min in sectors 27 to 55 and 200 s from sector 56.

**Second reduction, for vetting only: QLP** (HLSP `qlp`, `author="QLP"`), SAP_FLUX column.

- Tmag below 13.5, sectors 1 to 107 listed (https://archive.stsci.edu/hlsp/qlp).
- An independent photometry pipeline, so a transit seen in both is not an artefact of one of them
  (section 2, V7).
- SAP_FLUX is not detrended, so our own detrending applies. KSPSAP and `det_` fluxes are
  detrended by QLP and are not used.
- Known timing errors in sectors 74 to 79 (re-issued as v02) and 99 to 104 (being redelivered). Use
  v02 files and leave out sectors 99 to 104 until the redelivery is on MAST.

**Not used: TGLC.** Only sectors 1 to 55 are on MAST, and sectors 12 to 55 are not reachable
through the MAST API or lightkurve. It has no flux errors, and its calibrated fluxes are
detrended with a 1-day window (https://archive.stsci.edu/hlsp/tglc). Its Gaia-based
decontamination would help the contamination test, but the coverage gap rules it out for a first
batch.

### Data rules (new)

- Search set: the longest run of consecutive 200-s sectors (56 to 86), at most 13 sectors. One
  cadence keeps the noise model and the transit shape the same across the set.
- Hold-out: the nearest 200-s sector outside the run. If there is none, the nearest earlier sector
  at 10 min. A star needs a search set of at least 2 sectors and a hold-out sector.
- Longest period searched: a third of the search span, at most 20 d in pool A and at most 40 d in
  pool B. Rule D6 then also rejects 25.48 to 29.32 d (twice 13.7 d, 7% window). The cost of that
  window is measured by injection (section 3).

### Pools

| Pool | Stars | Purpose |
|---|---|---|
| A | TESS-SPOC FFI stars with no SPOC 2-minute light curve in any sector, search run of 2 to 5 sectors | Short periods on stars no SPOC 2-minute search has seen |
| B | Same, with a search run of 6 to 13 sectors (near the ecliptic poles) | Periods up to 40 d, small planets from many transits |

Stars with 2-minute data and many sectors are left out. The SPOC multi-sector search already
covers them, and the "trust the pipeline" check showed that it is hard to beat.

### Building the list

As in `RULES_DISCOVERY.md`, "Star lists" and "Blocks". In short:

1. TESS-SPOC target lists of sectors 27 to 86 (about 8.1 MB each). The download scripts give the
   same IDs but are 48.8 MB for one sector, so they are not used.
2. Stars with SPOC 2-minute data in any sector 1 to 109 are removed with a bulk list from the SPOC
   2-minute download scripts (`ffi.fetch_2min`). It agreed with all 4,306 cached per-star MAST
   searches.
3. TOIs, CTOIs and confirmed planets are removed, with lists dated 2026-12-15, fetched again on the
   day a candidate is reported. The 80 stars screened in the pilot are removed.
4. Tmag 10 to 13.5, radius 3 solar radii or less, and `disposition` not DUPLICATE or ARTIFACT come
   from one bulk TIC query (`Catalogs.query_criteria(catalog="Tic", ID=[...])`). On the 80 pilot
   stars it returned exactly the 80 IDs asked for.
5. Each pool is shuffled with seed 20261216 and cut into fixed blocks of 300 before any set runs,
   including blocks reserved for a change round (`results/discovery_blocks.json`).

## 2. What replaces "trust the pipeline"

SPOC also searches the TESS-SPOC FFI light curves. Single-sector searches began with sector 36, and
a multi-sector search of sectors 56 to 69 is published. Further multi-sector searches are planned
"as sector groups are processed" (https://archive.stsci.edu/hlsp/tess-spoc). So V9 keeps the "trust
the pipeline" check for FFI stars. The tests below add to it, where a TCE list does not reach. Each
catalogue is
downloaded once into `data/catalogs/` with its date, so no test depends on a live service during a
run.

**CDS:** On 2026-12-15 the CDS home page answered (HTTP 200), but its query endpoint
(`/viz-bin/asu-tsv`) gave HTTP 404 for every catalogue tried. That explains the failure of
2026-12-14. Of the six VizieR servers in astroquery 0.4.12, IDIA (`vizier.idia.ac.za`) and CfA
(`vizier.cfa.harvard.edu`) answered and served VSX. NAO, IUCAA and China-VO gave no answer. VizieR
queries go through IDIA or CfA.

| Test | What it does | Source and how it is fetched | Result |
|---|---|---|---|
| V1 EB catalogues | Is the star, or a star within 2 pixels (42"), a known EB at the same period or a multiple? | (a) TESS EB catalogue, Prša et al. 2022, one CSV from MAST (https://archive.stsci.edu/hlsp/tess-ebs). It has 4,584 EBs, all from 2-minute light curves (column `source`), so it catches neighbours, not FFI-only targets. (b) The Villanova catalogue (https://tessebs.villanova.edu/) has the same 4,584 rows (46 pages) with sector lists to 111. It adds nothing to (a) for V1. (c) Gaia DR3 eclipsing binaries, table `gaiadr3.vari_eclipsing_binary` on the ESA Gaia TAP (answered 2026-12-15). (d) VSX as VizieR table B/vsx/vsx from IDIA or CfA. AAVSO has no official VSX API. | Fail on a period match. Flag a catalogued EB nearby without one. |
| V2 Nearby stars | Could a neighbour make the dip? For each Gaia DR3 star within 2.5 arcmin, the depth it would need is the observed depth times the total flux over its flux. A neighbour that would need more than 100% is ruled out. | Gaia DR3 cone from the ESA archive (`astroquery.gaia`, `gaiadr3.gaia_source`). Fallback is the GAVO TAP (`gaia.dr3lite`, has ruwe) or the MAST Gaia DR3 cone (`Catalogs.query_region(..., catalog="Gaia")`). | Fail if a neighbour within 42" could make the dip and V6 shows a centroid shift of 3 sigma or more. Flag every other neighbour that could make it. |
| V3 RUWE | RUWE above 1.4 suggests an unresolved companion | The same Gaia query | Flag |
| V4 Odd-even | As now (`lib.vetting_verdict`) | Light curve | Fail at 3 sigma |
| V5 Secondary | As now | Light curve | Fail or flag, as now |
| V6 Centroid | As now, from MOM_CENTR1/2. A shift of 3 sigma or more turns a V2 flag within 42" into a fail. | Light curve | Flag at 3 sigma, input to V2 |
| V7 Second reduction | Depth at the found ephemeris in the QLP SAP flux, with our own detrending, in the same sectors | QLP light curves from MAST, fetched only for signals that pass detection | Fail if QLP shows the dip at under 3 sigma when the expected SNR there is 7 or more, or if the depths differ by 3 sigma or more |
| V8 Hold-out | As now (change 6) | Hold-out sector | Fail as now. "Untestable" blocks candidate status (section 4) |
| V9 SPOC TCE | Compare with SPOC TCEs: 2-minute TCEs, and TESS-SPOC FFI TCEs from the DV download scripts (each sector 36 to 86, and `s0056-s0069`), with periods from each star's `dvr.xml` | DV scripts on MAST, `data/catalogs/spoc_tce_all.csv.gz` | Rule 1 (TCE match, no TOI) fails only for a 2-minute TCE older than the 120-day review lag. An FFI TCE match is a flag, since TOI-team review of FFI TCEs is not documented. So rule 1 never fails a pool star. Rule 2 fails a signal with no TCE that reaches SPOC's 7.1 σ in a searched single sector, or across sectors 56 to 69 together, with 2 or more transits and a duration of 2 to 15 hours. Exact wording and sources in `RULES_DISCOVERY.md`. |
| V10 QLP searched it | QLP searches every star below Tmag 13.5. A strong signal on such a star with no TOI may have been seen and rejected. QLP's thresholds and rejections are not public, so this cannot be a fail test. | TOI list | Flag. Each flagged signal gets a written reason in its review. |

## 3. False-alarm rate and recovery before any search

As in `RULES_DISCOVERY.md`, "Thresholds" and "Negative set and recovery". In short:

1. **Thresholds.** The procedure of change 12 in each pool: blocks IA and IC set the thresholds,
   blocks IB and ID check them. Mark: at most 1%.
2. **Negative set.** Block EB, 300 Gaia DR3 eclipsing binaries with FFI data only, run with V1
   switched off. The TESS EB catalogue cannot supply this set, since all its stars have 2-minute
   data. Mark: at most 5% end as candidates.
3. **Known planets.** Block K, TOIs with disposition CP or KP and FFI data only. Mark: 90%.
4. **Injections.** Blocks INJ-A and INJ-B, scored twice: on detection alone, and with every fail
   test except V9. No pass mark.
5. **Change round.** If a mark is missed, one round of changes is allowed. The marks are then
   scored again on the reserved blocks. After that the method freezes.

The optional set of TOIs with disposition FP is not in the rules and is not run.

## 4. Candidate and review sheet

### What counts as a candidate

A signal is a candidate when every point below holds. Fixed before the search.

1. It passes D1 to D6 at the pool's threshold, with at least 3 full transits in the search set.
2. The hold-out test is "pass". "Untestable" is not enough.
3. It passes every vetting fail test (V1, V2, V4, V5, V7, V8, V9), and the radius is under 2 Jupiter
   radii.
4. Every flag (V1 nearby EB, V2, V3, V6, V10, V shape, density ratio) has a written reason in the
   review that the flag does not explain the signal.
5. It is not a duplicate. No TOI, CTOI or confirmed planet on the star or within 2 pixels has the
   same period or an integer multiple, checked on lists downloaded that day (ExoFOP guideline 5).
6. You review the sheet and agree.

By V9 rule 2, a candidate is always a signal below SPOC's 7.1 σ in every SPOC-searched single
sector and across sectors 56 to 69. The cost of that rule on real planets cannot be measured here
(`RULES_DISCOVERY.md`, V9).

**Worth a CTOI** means a candidate that also has a planet radius from the TIC radius, and
uncertainties on period, epoch, depth and duration. The code stores all four (`P_err`, `t0_err`,
`depth_err`, and `duration_err`, added 2026-12-15 from the same fit covariance as the period and
epoch errors). Upload then still needs the refereed paper from section 0.

### Review sheet, one per candidate

The 12 panels of `figures.sheet`, plus:

- A map of Gaia neighbours on the TESS pixel grid, with the aperture, the centroid shift and the
  neighbours that could make the dip (V2).
- The QLP fold at the same ephemeris, beside our fold (V7).
- Depth per sector across the search run (pool B can have 13).
- A table of each catalogue check, with source, date of download and result (V1, V3, V9, V10, and
  the duplicate check).
- TIC values: Tmag, Teff, radius, density, contamination ratio (`contratio`, may be empty off the
  CTL).
- The ExoFOP fields: period, epoch (BJD), depth (ppm) and duration (h), each with its uncertainty.

## 5. Run time and disk for a first batch of 300 stars

Measured in the pilot of 2026-12-15 (`pilot.py`, `results/pilot_ffi.jsonl`), 10 stars in each pool,
20 processes. The estimates of the first version of this plan are replaced.

**Pool sizes** before screening, from the TESS-SPOC target lists: pool A 467,722 stars, pool B 46,333
stars (TOIs and CTOIs removed).

**Screening** (SPOC 2-minute check, then Tmag and radius from the first file):

| | Pool A | Pool B |
|---|---|---|
| Stars screened | 40 | 40 |
| Kept | 19 (48%) | 14 (35%) |
| Has SPOC 2-minute data | 8 | 11 |
| Tmag outside 10 to 13.5 | 8 | 6 |
| Radius over 3 solar radii | 5 | 9 |
| Median time per star | 46 s | 55 s |

Screening of 80 stars took 779 s of wall time. The SPOC 2-minute search on MAST sets the pace, at 4
calls at once. Direct light-curve downloads are fast.

**Screening with a bulk check (2026-12-15).** The 2-minute check now uses the SPOC 2-minute bulk
download scripts of sectors 1 to 109 (597,117 stars, `ffi.fetch_2min`). It agrees with all 4,306
cached per-star MAST searches. On the same 80 pilot stars it gave the same outcome for all 80, with
fresh downloads: 11 s of wall time instead of 779 s, median 1.1 s per star instead of 53 s.

**Per kept star:**

| | Pool A | Pool B |
|---|---|---|
| Search sectors | mean 2.2 (8 of 10 have 2) | mean 8.3, up to 12 |
| Download and read | mean 7 s | mean 11 s |
| Search (`lib.analyse`) | mean 26 s, up to 73 s | mean 401 s, 287 s at 6 sectors to 581 s at 11 |
| Gaia cone (2.5 arcmin) | mean 5 s | mean 5 s |
| QLP, 2 sectors | mean 20 s, 1.2 MB | mean 19 s, 1.3 MB |
| Light-curve disk | mean 3.1 MB | mean 10.7 MB |

The search time grows about in proportion to the number of sectors, less steeply than the first
version assumed. 10 of the 20 hold-out sectors are 10-min sectors (27 to 55).

**One batch of 300 kept stars**, with screening and searching in one stream as `run.py` does:

| | Pool A | Pool B |
|---|---|---|
| Stars screened | about 625 | about 860 |
| Screening wall time | about 1.7 h | about 2.3 h |
| Search computing (18 processes) | about 7 min | about 1.9 h |
| Wall time | about 2 h | about 2.5 h |
| Disk | about 1.3 GB | about 3.8 GB |

These batch times used the per-star MAST search. With the bulk check, screening takes minutes, so
a batch takes about 15 minutes in pool A and about 2 h in pool B.

**Full round** (section 3 and one search batch in each pool): pool A has 5 batches (IA, IB, EB,
injections, search) and pool B has 4 (IC, ID, injections, search). Injection batches search twice
per star. With the per-star MAST search that came to about 22 h. With the bulk check it comes to
about 11 h of wall time, almost all of it pool B searching, and about 22 GB of disk. The disk has 919 GB free (checked 2026-12-15).

## 6. Freeze

As in `RULES_DISCOVERY.md`, "Order and freeze". The rules were approved and fixed on 2026-12-15,
before any block ran. At most one round of changes is allowed, scored on reserved blocks, and then
the method freezes. The pilot stars are left out of every block.

## 7. Checks of 2026-12-15

| Item | Result |
|---|---|
| TESS-SPOC file size | 1.24 MB for a 200-s file (sector 56). The target list of a sector is about 8.1 MB. The light-curve download script is 48.8 MB for one sector. |
| Gaia EB table | `gaiadr3.vari_eclipsing_binary` answers on the ESA Gaia TAP, with `source_id`, `global_ranking` and `frequency`. `gaiadr3.gaia_source` has `ruwe`. |
| VSX on VizieR mirrors | IDIA and CfA serve B/vsx/vsx. CDS query endpoint HTTP 404. NAO, IUCAA and China-VO no answer. |
| Villanova row count | 4,584 rows (45 pages of 100 and 84 on page 46), the same stars as Prša et al. 2022. All 4,584 rows in the MAST CSV have source "Light Curve File (LCF)". |
| Download scripts | 48.8 MB for sector 56. Replaced by the 8.1 MB target lists (section 1). |
| Found on the way | SPOC searches TESS-SPOC FFI light curves for TCEs (section 2, V9). |

## 8. Order of work

As in `RULES_DISCOVERY.md`, "Order and freeze":

1. Write the blocks, write V1 to V10 and test them on the pilot stars for crashes only.
2. Blocks IA and IC set the thresholds. IB and ID check them.
3. Blocks EB, K, INJ-A and INJ-B.
4. Score every mark before any search block runs. One change round at most, scored on the reserved
   blocks.
5. Blocks SEARCH-A and SEARCH-B, review sheets, your review.
