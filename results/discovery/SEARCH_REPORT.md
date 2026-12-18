# Discovery search: final report

Date: 2026-12-17. Method: `RULES_DISCOVERY.md`, frozen on 2026-12-17 after its one change round.

**Result: no planet candidate in 600 stars.** One signal, on TIC 230133616, met every automatic point of
"Candidate". The review found that it is not a planet and is likely an eclipsing binary with a
low-mass star. The search found about 4 in 10 of injected transits (SNR 4 to 20) and about 2 in 3
known planets, so this null result is weak. See "Completeness".

## Blocks

| Block | Stars | Search runs | Longest period | Threshold | Run (2026-12-17) | Errors |
|---|---|---|---|---|---|---|
| SEARCH-A | 300 | 2 to 5 sectors | 20 d | 10.4975 | 14:31 to 14:50 | 0 |
| SEARCH-B | 300 | 6 to 13 sectors | 40 d | 10.8097 | 15:34 to 18:45 | 0 |

- **Data:** TESS-SPOC FFI light curves, sectors 56 to 86, with one hold-out sector a star.
- **Vetting:** V1 used the catalogues of the change round (`data/catalogs/vet_context_2026-12-15_round`).
- **Run notes:** SEARCH-B first started at 14:50. Its driver stopped three times on HTTP 503 errors
  from the ESA Gaia archive, during the fetch of Gaia cones before any star ran. The 140 missing
  cones were then fetched one at a time (15:06 to 15:34), and SEARCH-B ran from 15:34 with no
  error. No star result came from a failed run.

| Count | SEARCH-A | SEARCH-B |
|---|---|---|
| Signals searched (3 a star) | 900 | 900 |
| Signals that pass D1 to D6 | 5, on 4 stars | 13, on 12 stars |
| Signals that meet points 1, 2, 3 and 5 of "Candidate" | 0 | 1 |
| Candidates after review (points 4 and 6) | 0 | 0 |

Why the detections failed (a signal can fail more than one test):
- **SEARCH-A:**
  - hold-out untestable or failed ×4
  - V1 ×2, V7 ×2, V9 ×2, V2 ×1
  - secondary eclipse ×1
  - radius over 2 RJ ×2
- **SEARCH-B:**
  - hold-out untestable or failed ×8
  - V7 ×4, V9 ×4, V2 ×1
  - odd-even ×2
  - radius over 2 RJ ×3

## The one signal: TIC 230133616 (SEARCH-B)

- **Signal:** P = 23.75273 ± 0.00017 d and depth 5,630 ± 82 ppm, with 10 transits in sectors 73 to
  84. SNR 69.1. The hold-out transit in sector 86 passed.
- **Automatic result:** it met points 1, 2, 3 and 5 of "Candidate", with five flags (V2, V3,
  per-transit depths, V9, V10).
- **Review** (`results/discovery/review_TIC230133616/REVIEW.md`):
  - The transit is flat-bottomed, on the target, and shows no secondary eclipse at any phase.
  - Gaia DR3 shows RV variability (robust amplitude 37.8 km/s, p = 2.8e-7) that no planet can
    cause, and RUWE 3.79.
  - The radius is 1.81 RJ with the TIC stellar radius.
  - The transit density is 2.5 times the TIC density, which an eccentric orbit can explain.
  - SPOC found the signal as an FFI TCE in its sectors 56 to 69 search (MES 41.9), but it is not a
    TOI.
- **Outcome:** point 4 is not met, since no reason was written for the V3 (RUWE) flag. At point 6
  the reviewer decided, in the reviewer's words: "not a planet; likely an eclipsing binary with a
  low-mass star (evidence: Gaia RV variability ~38 km/s, radius 1.81 RJ, eccentric-orbit density,
  RUWE companion)".

## Completeness

All intervals are 95% Clopper-Pearson.

**Known planets (mark 90%, missed).**
- **K-A-r:** 16 of 24 (66.7%, 44.7% to 84.4%).
- **K-B-r:** 11 of 17 (64.7%, 38.3% to 85.8%).
- Of the 14 missed planets, V1 failed 7. Five of these are listed in the TESS EB catalogue and two
  in VSX (see "Catalogue issues").
- **The K blocks were too small to prove 90%, even at a perfect score.** With all planets recovered,
  the lower bound would be 85.8% (24 planets) and 80.5% (17 planets). A block needs at least 36
  planets.

**Injections, score 2** (found, passing D1 to D6 and every fail test except V9):

| Pool | Outside the D6 windows | D6 window 12.74 to 14.66 d | D6 window 25.48 to 29.32 d |
|---|---|---|---|
| A (INJ-A-r) | 118 of 290 (40.7%, 35.0% to 46.6%) | 0 of 9 | not searched (P max 20 d) |
| B (INJ-B-r) | 178 of 523 (34.0%, 30.0% to 38.3%) | 0 of 30 | 0 of 47 |

- **Injection design:** periods log-uniform 0.7 d to the longest period searched, injected SNR
  uniform 4 to 20. Score 2 rises with SNR:
  - SNR 4 to 10: 0% to 11% in pool A and 1% to 5% in pool B.
  - SNR 14 to 20: 73% to 79% in pool A and 49% to 69% in pool B.
- **D6 windows:** the search is blind within 7% of 13.7 d and its multiples, by rule D6.
- **Errors:** INJ-A-r had 1 error (TIC 408745022, HTTP 404), so 299 injections. INJ-B-r had none
  after a second pass, which cleared 24 MAST failures.

**False alarms (marks met).**
- **IB:** 0 of 300 (0.0%, 0.0% to 1.2%) at threshold A.
- **ID:** 3 of 300 (1.0%, 0.2% to 2.9%) at threshold B.
- **EB** (eclipsing binaries passed as candidates): 0 of 300 (0.0%, 0.0% to 1.2%). Pool A 0 of 245
  (up to 1.5%). Pool B 0 of 55 (up to 6.5%). Pool B is too small to prove the 5% mark.

**Not measured.** V9 rule 2 fails any signal that SPOC should have found without a TCE. Its cost on
planets that SPOC missed cannot be measured, since an injected transit is not in SPOC's data.

## Catalogue issues found

The full audit, with sources and fetch dates, is in
`results/catalogue_audit_2026-12-17/AUDIT.md`.

1. **VSX type "EP" is a planetary transit, not an eclipsing binary.** Before the change round, V1
   counted every VSX type beginning with "E" as an eclipsing binary. That set includes EP, which VSX
   defines as "Stars showing planetary transits", and also ELL, EXOR and E-DO.
   - In the first known-planet blocks, V1 failed 16 planets, 14 of them on an EP entry.
   - 1,755 VSX rows have an EP part.
   - The change round fixed this (`catalogs.vsx_is_eb`).
   - Three Kepler planets still carry an EB type in VSX: Kepler-471 b (EA, at twice the planet
     period), Kepler-491 b (EA, at twice the period) and Kepler-63 b (E, at the period).
2. **The TESS EB catalogue (Prša et al. 2022) lists 7 known planets as eclipsing binaries.** The
   planets are HAT-P-24 b, TOI-157 b, TrES-2 b, WASP-126 b, TOI-216 c, TOI-150 b and TOI-1248 b.
   - All 7 match the planet period, except TrES-2 b, which is listed at twice its period with two
     equal "eclipses" half an orbit apart.
   - The MAST v1.0 table has no column that marks a planet.
   - The live catalogue flags 5 of the 7 as "Ambiguous". The paper uses that subcategory for EBs
     whose period was ambiguous, not for planets. TOI-216 and TOI-157 carry no flag.
   - V1 fails any of these at the planet period.
