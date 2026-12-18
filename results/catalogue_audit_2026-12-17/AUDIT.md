# Audit: known planets in two eclipsing-binary catalogues

Date: 2026-12-17. This audit came from the known-planet blocks of the discovery search
(`RULES_DISCOVERY.md`, test V1). V1 fails a signal when an EB catalogue lists a star within 42" at
the signal period. Planets that the catalogues list as EBs are therefore lost.

## Sources

| Source | Version and date |
|---|---|
| TESS EB catalogue, MAST HLSP `hlsp_tess-ebs_tess_lcf-ffi_s0001-s0026_tess_v1.0_cat.csv` (Prša et al. 2022, ApJS 258, 16) | fetched 2026-12-15, 4,584 rows |
| TESS EB live catalogue, tessebs.villanova.edu, `search_results?tic=<TIC>` | fetched 2026-12-17 (03:20 UTC, 2026-12-18). The values read from each page, with its URL and fetch time, are in `tessebs_pages_2026-12-17.csv`. The pages can be refetched from those URLs |
| Prša et al. 2022, arXiv:2110.13382v1 | read 2026-12-17 |
| VSX, VizieR `B/vsx/vsx` | fetched 2026-12-15 |
| VSX type definitions, vsx.aavso.org/index.php?view=about.vartypes | read 2026-12-17 |
| NASA Exoplanet Archive `pscomppars`, ExoFOP TOI list | fetched 2026-12-15 and 2026-12-17 |

## 1. VSX: the type prefix "E" includes planetary transits

VSX type EP means "Stars showing planetary transits". A filter on types that begin with "E" also
takes EP, ELL (rotating ellipsoidal variable), EXOR (eruptive) and E-DO (disk occultation).
- In the VSX table of 2026-12-15, 1,755 rows have an EP part, and 4 of them also have an EA part,
  like EA+EP.
- In the first known-planet blocks of this search, V1 used the "E" prefix. It failed 16 known
  planets, 14 of them on an EP entry. The change round of 2026-12-17 counts only E, EA, EB, EW, EC,
  ED and ESD, never EP (`catalogs.vsx_is_eb`). With that rule V1 passes 13 of the 16.

**VSX entries with an EB type on known planets** (nearest entry within 42"):

| Planet | TIC | Planet period (d) | VSX entry | VSX type | VSX period (d) | Ratio |
|---|---|---|---|---|---|---|
| Kepler-471 b | 268604331 | 5.014235 | KID 07778437 | EA | 10.028413 | 2.000 |
| Kepler-491 b | 158388163 | 4.225385 | KID 06849046 | EA | 8.451159 | 2.000 |
| Kepler-63 b | 299158887 | 9.434151 | KIC 11554435 | E | 9.434156 | 1.000 |

TrES-2 b, WASP-126 b and HAT-P-24 b have VSX entries of type EP at the planet period, which is
correct.

## 2. TESS EB catalogue: 7 known planets listed as eclipsing binaries

| Planet | TIC | TOI, disposition | Planet period (d) | Catalogue period (d) | Ratio | Secondary in v1.0 | Morph | Live flag | Block |
|---|---|---|---|---|---|---|---|---|---|
| HAT-P-24 b | 440777904 | 511.01, KP | 3.35524 | 3.3565037 | 1.0004 | none | 0.349 | A (Ambiguous) | K |
| TOI-157 b | 140691463 | 157.01, CP | 2.0845435 | 2.0845385 | 1.0000 | none | 0.300 | none | K |
| TrES-2 b | 399860444 | 2140.01, KP | 2.47063 | 4.9411561 | 2.0000 | 16,585 ppm at phase 0.500 (primary 18,041 ppm) | 0.163 | A (Ambiguous) | K-A-r |
| WASP-126 b | 25155310 | 114.01, KP | 3.28883 | 3.2887910 | 1.0000 | none | 0.349 | A (Ambiguous) | K-B-r |
| TOI-216 c | 55652896 | 216.01, CP | 34.525528 | 34.5183353 | 0.9998 | none | 0.057 | none | K-B-r |
| TOI-150 b | 271893367 | 150.01, CP | 5.857487 | 5.8574622 | 1.0000 | none | 0.338 | A (Ambiguous) | K-B-r |
| TOI-1248 b | 232612416 | 1248.01, CP | 4.3601561 | 4.3601328 | 1.0000 | none | 0.197 | A (Ambiguous) | K-B-r |

- **Planet periods.** These come from the NASA Exoplanet Archive (2026-12-15). The archive names
  TOI-216 c and TOI-150 b "TOI-216.01" and "TOI-150.01". The names TOI-216 c (P 34.5 d) and TOI-150 b
  are those of Dawson et al. (2019) and Kossakowski et al. (2019).
- **No column marks a planet.** The MAST v1.0 table has `tess_id`, `signal_id`, dates, position,
  `Tmag`, ephemeris, `morph_coeff`, polyfit and two-Gaussian eclipse parameters, and `sectors`. The
  VizieR version (J/ApJS/258/16) has the same columns plus links.
- **The live catalogue has a "Flags" column** that v1.0 lacks. It shows "A" (tooltip "Ambiguous")
  for 5 of the 7, and nothing for TOI-216 and TOI-157. Its search page offers these filters:
  confirmed EBs only, ambiguous, single events, pulsating components, heartbeats, multis. None of
  them is a planet flag.
- **What "ambiguous" means.** Prša et al. (2022) describe a triage "subcategory" for "eclipsing
  binaries where the period was ambiguous (whether there are two nearly identical primary and
  secondary eclipses or no visible secondary eclipse)". It marks an uncertain period, not a
  possible planet. A transiting planet without a secondary eclipse fits it by construction.
- **The paper's EB score already penalises TOIs.** "Candidates that are TOIs are given a score of
  0" in the TCE/TOI test. The paper does not mention known planets, planet hosts or their removal.
  These 7 entries passed the triage all the same.
- **TrES-2 b** is listed at twice the planet period. Its "primary" and "secondary" are two
  consecutive transits of equal depth, half an orbit apart.

## Effect on the search

- The 5 entries in K-A-r and K-B-r (TrES-2 b, WASP-126 b, TOI-216 c, TOI-150 b, TOI-1248 b) failed
  V1. These were 5 of the 14 known planets that the search missed after the change round. The
  rules made no exemption, so the K scores show the cost that a new planet in these catalogues would
  pay. The search pools hold no TOI stars.
- The VSX entries on Kepler-471 b and Kepler-63 b failed V1 in K-A-r (2 more of the 14 misses).

## For anyone who uses these catalogues as an EB veto

- Match against TOI and planet lists before a catalogue entry rejects a transit signal.
- In VSX, select EB types by their main type, not by the first letter, and leave out EP.
- In the TESS EB catalogue, read the live "Flags" column. "Ambiguous" entries without a secondary
  eclipse include known planets.

## Related public work (checked 2026-12-17)

- The Skydex finding `vultur-eb-catalogue-purity` uses the Prša catalogue as a control sample. Its
  ledger `prsa_ledger_197.csv` holds TIC 399860444 (TrES-2 b) as a credible eclipse (`credible`
  True), with VSX type EP. That finding does not discuss known planets in the catalogue.
- No Skydex finding or pull request covers known planets in the TESS EB catalogue or VSX type EP as
  an EB veto (repository `macrogrants/skydex` at commit 28ba47b, 2026-12-18 00:55 UTC).
