# Review of TIC 230133616 (SEARCH-B), points 4 to 6

Review date: 2026-12-17. This file records the review of the only automatic candidate of SEARCH-B.
It changes no rule, threshold or code of the method. Nothing was posted or submitted.

**Point 6, decision of the reviewer (2026-12-17), in the reviewer's words:** "not a planet; likely
an eclipsing binary with a low-mass star (evidence: Gaia RV variability ~38 km/s, radius 1.81 RJ,
eccentric-orbit density, RUWE companion)". Point 6 is not met, so TIC 230133616 is not a candidate
under "Candidate" in `RULES_DISCOVERY.md`. SEARCH-A and SEARCH-B have no planet candidate.

**Recommendation for point 6, as given before the decision: likely eclipsing binary or blend.** Do
not agree yet. The photometry
shows a clean, flat-bottomed transit on the target, but Gaia DR3 shows that the star varies in
radial velocity at a level no planet can cause, and that it has an unresolved companion. Point 4
is not met for the V3 flag. See "Recommendation" at the end.

**Correction to the search report of 2026-12-17.** That report said V9 found "2 matching SPOC FFI
TCEs". The star has 2 SPOC FFI TCEs, but only 1 matches the signal period. That is the sectors 56
to 69 TCE (P 23.757 d). The sector 57 TCE has P 14.90 d (see "Point 4, V9").

## Files

| File | What it holds |
|---|---|
| `scripts/point5.py` | Point 5 duplicate check on the lists of 2026-12-17 |
| `scripts/fetch_star.py` | Gaia DR3 and VizieR queries |
| `scripts/review.py` | Depths, CROWDSAP and FLFRCSAP, transit fits, secondary search |
| `scripts/figures_review.py` | The three figures |
| `scripts/blend_check.py` | Blending check of 2026-12-18 (catalogues within 10', Gaia stars within 2') |
| `exofop_page_2026-12-17.csv` | The values read from the ExoFOP-TESS page of TIC 230133616, with its URL and fetch time |
| `tessebs_live_2026-12-18.csv` | The live TESS EB catalogue queries of the blending check, with their URLs, fetch time and counts |
| `fetched_2026-12-17/`, `fetched_2026-12-18/` | Not in this repository. `scripts/fetch_star.py` refetches the Gaia DR3 and VizieR queries of 2026-12-17, and `scripts/blend_check.py` refetches every reply of the blending check. The ExoFOP lists and page can be refetched from their URLs |
| `data/blend_check.json` | All numbers of the blending check |
| `data/review_results.json` | All numbers in this file |
| `figures/fold.png` | Folded transit with the model, the whole orbit, and the secondary search |
| `figures/transits.png` | Each transit on its own, PDCSAP and SAP |
| `figures/depth_per_sector.png` | Depth per sector and per transit, with CROWDSAP and FLFRCSAP |

**Data used.** The method used sectors 73 to 84 (search) and 86 (hold-out). The star also has
TESS-SPOC light curves in sectors 40, 47 to 54, 56, 57, 59 and 60, which the method did not use.
This review uses all 26 sectors and marks the 13 extra sectors apart. Sectors 40 to 54 have
600-second cadence, and the others 200 seconds. Each sector is detrended as the method does
(`vet.masked_flat`, biweight, window 3 times the 8-hour box, transit masked).

## 1. Point 5, lists fetched on 2026-12-17

All lists were fetched at 2026-12-18 02:43:57 UTC (2026-12-17, 21:43 local time).

| Source | Rows | Result |
|---|---|---|
| ExoFOP TOI list (`download_toi.php`) | 8,183 | No TOI on TIC 230133616 and none within 150". Same TIC IDs as the list of 2026-12-15 |
| ExoFOP CTOI list (`download_ctoi.php`) | 5,139 | No CTOI on the star and none within 150" |
| NASA Exoplanet Archive, `pscomppars` | 6,488 | No planet on the star and none within 150" |

The rule tests the star and 42". No entry exists within 150", so no period test was needed.
**Point 5 is met.**

**ExoFOP-TESS page for TIC 230133616**, fetched 2026-12-17 (values in `exofop_page_2026-12-17.csv`). It
says:
- "Confirmed Planet(s): N/A"
- "TOIs 0", "CTOIs 0", "Planet Params 0"
- "Stellar Params 1" (TIC v8.2, dated 2019-04-15)
- "Stellar Companions 0"
- "Imaging 0", "Spectroscopy 0", "Time Series 0", "Files 0"
- "Observing Notes 0"
- "Community Planet Candidates 0"
- "TIC Contamination Ratio: 0.007515"

The page has no section for TCEs or TCE dispositions. It has no community notes, imaging or
spectroscopy. The TCE facts come from the SPOC DV files in "Point 4, V9".

**SIMBAD** answered "Page unavailable" to the TAP and identifier queries on 2026-12-17. It was not
used.

## 2. Depth per transit and per sector

**Measure.** Box depth at the method's ephemeris (P 23.752733 d, t0 BTJD 3465.01395) and 8-hour
box, with the method's error (white noise per point and red noise per transit). "Full" means at
least half the expected points in the box, as D1 counts.

**Dilution values.** CROWDSAP and FLFRCSAP come from the header of each light curve's first
extension. PDCSAP removes the share (1 - CROWDSAP) of the median flux and divides by FLFRCSAP. A
transit on the target is therefore deeper in PDCSAP than in SAP by the factor 1 / CROWDSAP, and
FLFRCSAP does not change the relative depth.

### Per transit

| Sector | Use | Epoch | BTJD | PDCSAP depth (ppm) | SAP depth (ppm) | SAP / PDCSAP | Note |
|---|---|---|---|---|---|---|---|
| 40 | extra | -45 | 2396.141 | 5832 ± 244 | 5977 | 1.025 | |
| 47 | extra | -37 | 2586.163 | 5193 ± 216 | 6994 | 1.347 | |
| 48 | extra | -35 | 2633.668 | 5771 ± 219 | 5773 | 1.000 | SAP also has epoch -36 (7911 ppm), not in PDCSAP |
| 49 | extra | -34 | 2657.421 | 4679 ± 243 | 5023 | 1.073 | |
| 52 | extra | -31 | 2728.679 | 5860 ± 248 | 5912 | 1.009 | |
| 53 | extra | -30 | 2752.432 | 5955 ± 231 | 5851 | 0.982 | |
| 54 | extra | -29 | 2776.185 | 6506 ± 327 | 7169 | 1.102 | slow ramp after egress |
| 56 | extra | -26 | 2847.443 | 6023 ± 216 | 5907 | 0.981 | |
| 57 | extra | -25 | 2871.196 | 6508 ± 208 | 6253 | 0.961 | |
| 59 | extra | -23 | 2918.701 | 5649 ± 199 | 5512 | 0.976 | |
| 60 | extra | -22 | 2942.454 | 6567 ± 207 | 5840 | 0.889 | |
| 73 | search | -7 | 3298.745 | 3502 ± 217 | 7784 | 2.223 | PDCSAP rises in mid-transit, SAP falls far deeper |
| 74 | search | -6 | 3322.498 | 5833 ± 242 | 5645 | 0.968 | |
| 76 | search | -3 | 3393.756 | 7005 ± 328 | 6665 | 0.951 | SAP also has epoch -4 (4617 ppm), not in PDCSAP |
| 77 | search | -2 | 3417.508 | 3872 ± 1074 | | | partial, egress only |
| 78 | search | -1 | 3441.261 | 5759 ± 230 | 5856 | 1.017 | |
| 79 | search | 0 | 3465.014 | 5287 ± 227 | 5308 | 1.004 | |
| 80 | search | 1 | 3488.766 | | 6518 | | in SAP only |
| 81 | search | 2 | 3512.519 | 5602 ± 217 | 5565 | 0.993 | |
| 82 | search | 3 | 3536.272 | 6072 ± 216 | 6020 | 0.991 | |
| 83 | search | 4 | 3560.025 | 5876 ± 238 | 6369 | 1.084 | starts in a gap |
| 83 | search | 5 | 3583.778 | 5018 ± 232 | 6172 | 1.230 | data end 2 hours after mid-transit |
| 84 | search | 6 | 3607.530 | 6260 ± 236 | 6009 | 0.960 | |
| 86 | hold-out | 8 | 3655.036 | 6534 ± 226 | 5749 | 0.880 | |

### Per sector

| Sector | Use | Camera/CCD | Transits | PDCSAP depth (ppm) | SAP depth (ppm) | CROWDSAP | FLFRCSAP |
|---|---|---|---|---|---|---|---|
| 40 | extra | 3/1 | 1 | 5832 ± 244 | 5977 | 0.9793 | 0.7801 |
| 47 | extra | 4/2 | 1 | 5193 ± 216 | 6994 | 0.9870 | 0.8128 |
| 48 | extra | 4/2 | 1 | 5771 ± 219 | 6842 | 0.9770 | 0.7558 |
| 49 | extra | 4/1 | 1 | 4679 ± 243 | 5023 | 0.9590 | 0.8238 |
| 50 | extra | 4/1 | 0 | | | 0.9823 | 0.8172 |
| 51 | extra | 4/1 | 0 | | | 0.9764 | 0.8135 |
| 52 | extra | 3/1 | 1 | 5860 ± 248 | 5912 | 0.9803 | 0.7829 |
| 53 | extra | 3/1 | 1 | 5955 ± 231 | 5851 | 0.9787 | 0.7750 |
| 54 | extra | 4/4 | 1 | 6506 ± 327 | 7169 | 0.9721 | 0.8244 |
| 56 | extra | 4/3 | 1 | 6023 ± 216 | 5907 | 0.9856 | 0.8123 |
| 57 | extra | 4/3 | 1 | 6508 ± 208 | 6253 | 0.9754 | 0.7635 |
| 59 | extra | 4/2 | 1 | 5649 ± 199 | 5512 | 0.9915 | 0.7550 |
| 60 | extra | 4/2 | 1 | 6567 ± 207 | 5840 | 0.9827 | 0.8374 |
| 73 | search | 4/2 | 1 | 3502 ± 217 | 7784 | 0.9838 | 0.7922 |
| 74 | search | 3/2 | 1 | 5833 ± 242 | 5645 | 0.9605 | 0.8708 |
| 75 | search | 2/1 | 0 | | | 0.9735 | 0.7371 |
| 76 | search | 2/2 | 1 | 7005 ± 328 | 5641 | 0.9481 | 0.8139 |
| 77 | search | 3/1 | 0 (1 partial) | | | 0.9765 | 0.7728 |
| 78 | search | 3/1 | 1 | 5759 ± 230 | 5856 | 0.9832 | 0.7786 |
| 79 | search | 3/1 | 1 | 5287 ± 227 | 5308 | 0.9819 | 0.7719 |
| 80 | search | 4/4 | 0 | | 6518 | 0.9831 | 0.8049 |
| 81 | search | 4/4 | 1 | 5602 ± 217 | 5565 | 0.9789 | 0.7903 |
| 82 | search | 4/3 | 1 | 6072 ± 216 | 6020 | 0.9857 | 0.7688 |
| 83 | search | 4/3 | 2 | 5437 ± 166 | 6268 | 0.9870 | 0.7540 |
| 84 | search | 4/3 | 1 | 6260 ± 236 | 6009 | 0.9764 | 0.8171 |
| 86 | hold-out | 4/2 | 1 | 6534 ± 226 | 5749 | 0.9809 | 0.8400 |

### Tests

| Set | Weighted mean (ppm) | chi-square / dof | p |
|---|---|---|---|
| PDCSAP per transit, search | 5521 ± 74 | 134.5 / 9 | 1.4e-24 |
| PDCSAP per transit, search and hold-out | 5619 ± 70 | 152.6 / 10 | 1.1e-27 |
| PDCSAP per transit, all sectors | 5745 ± 49 | 219.4 / 21 | 5.3e-35 |
| Same, without sector 73 | 5866 | 106.5 / 20 | |
| Same, search and hold-out, without sector 73 | 5868 | 46.1 / 9 | |
| SAP per sector, all sectors | 6135 ± 56 | 132.2 / 20 | 1.5e-18 |

- Spearman rank correlation of the PDCSAP depth with CROWDSAP: -0.35 (p = 0.12) on all sectors,
  -0.58 (p = 0.08) on the search and hold-out sectors.
- Of the PDCSAP depth with FLFRCSAP: 0.32 (p = 0.16) on all sectors.
- Of the SAP depth with CROWDSAP: 0.20 (p = 0.38) on all sectors.

**Answer: the depth differences do not follow the dilution corrections.**
- The CROWDSAP correction changes the depth by 0.9% to 5.5% (CROWDSAP 0.948 to 0.991). The
  per-sector PDCSAP depths range from 3,502 to 7,005 ppm, which is -39% to +22% of the mean.
- No correlation with CROWDSAP or FLFRCSAP is significant.
- If the correction were the cause, SAP / PDCSAP would equal CROWDSAP (0.95 to 0.99) in every
  transit. The measured ratio is 0.88 to 2.22, with a median of 0.996.
- The depths follow the data reduction instead. The same transit differs between SAP and PDCSAP by
  572 ppm rms (sector 73 left out), which equals the excess scatter of the PDCSAP depths (550 ppm rms
  against errors of about 230 ppm). The worst transits have visible systematics. They are sector 73 (PDCSAP
  rises in mid-transit and SAP falls to about 2 times the depth), sector 54 (a slow ramp after
  egress) and sector 83 epoch 5 (data end in mid-transit).
- The depth shows no trend between 2021 (sector 40) and 2024 (sector 86). Spearman correlation of
  depth with time is 0.18 (p = 0.41) over the 22 full transits.

## 3. Star and blend checks

### The star

| Quantity | TIC v8.2 (ExoFOP) | Gaia DR3 |
|---|---|---|
| Teff | 6162 ± 134 K | GSP-Phot: no value |
| logg | 3.70 ± 0.09 | GSP-Phot: no value |
| Radius | 2.53 ± 0.15 R☉ | GSP-Phot and FLAME: no value |
| Mass | 1.17 ± 0.16 M☉ | FLAME: no value |
| Density | 0.102 ± 0.025 g/cm³ | |
| Luminosity | 8.29 ± 0.71 L☉ | |
| Distance | 1065 ± 43 pc | parallax 0.953 ± 0.040 mas |
| Tmag, G | 12.20 | 12.59 |

**Is the star evolved?** It is a subgiant if the TIC values are right, not a giant. A
main-sequence F8V star (6,180 K) has a radius of 1.22 R☉ (Mamajek table, version 2022.04.16). The
TIC radius is 2.1 times that, and logg 3.70 is below the main sequence. The TIC radius comes from
the luminosity of a single star at the Gaia distance. Light from a companion, or a parallax biased
by the companion (RUWE 3.79), would make it too large.

### Binary evidence behind RUWE 3.79

| Check | Result |
|---|---|
| RUWE | 3.785 |
| Astrometric excess noise | 0.392 mas, significance 172 |
| `ipd_frac_multi_peak`, `ipd_gof_harmonic_amplitude` | 0 and 0.020. No double image in the Gaia scans |
| `duplicated_source` | false |
| `non_single_star` | 0. No row in `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`, `nss_vim_fl` or `binary_masses` |
| Gaia sources within 30" | the star only |
| El-Badry, Rix and Heintz (2021) wide binaries (VizieR J/MNRAS/506/2269) | not listed |
| Gaia DR3 variability tables | no row in `vari_summary` or `vari_classifier_result` |
| DSC binary-star probability (`classprob_dsc_combmod_binarystar`) | 0.0004 |
| **Gaia RVS radial velocity** | -9.0 ± 2.9 km/s from 19 transits over 904 days. `rv_amplitude_robust` 37.8 km/s. `rv_chisq_pvalue` 2.8e-7. `rv_renormalised_gof` 4.18 |

- **The star is RV variable by the Gaia DR3 rule.** Katz et al. (2023) call a star RV variable when
  `rv_chisq_pvalue` ≤ 0.01 and `rv_renormalised_gof` > 4. The rule is most reliable with 10 or more
  transits, and this star has 19.
- **No planet can cause this.** At P = 23.75 d around 1.17 M☉, a 1 MJ planet gives K = 64 m/s and a
  13 MJ companion gives K = 0.82 km/s. A star of 0.15, 0.2 or 0.3 M☉ gives K = 9.2, 12.0 or 17.2 km/s.
- **The 23.75-day orbit cannot cause the RUWE.** Its separation is about 0.18 AU, which is 0.17 mas
  at 1,050 pc. The photocentre moves by less than that, against an excess noise of 0.39 mas. The RUWE
  points to a further companion on a wider orbit, unresolved by Gaia (no double image).
- The Gaia multiple-star classifier (MSC) gives 6,276 K and 5,769 K for two stars at 756 pc. MSC fits
  every source as a pair, so this is not evidence on its own.

### Stellar density from the transit shape

Limb-darkened fit (TLS transit model, quadratic limb darkening fixed at u1 = 0.346 and u2 = 0.226
from the Claret TESS table at 6,162 K and logg 3.70). Circular orbit. All 26 sectors, 3,502 bins of
10 minutes within 0.6 d of each full transit. Ensemble MCMC.

| Parameter | No dilution | Dilution free |
|---|---|---|
| P (d) | 23.753045 ± 0.000046 | 23.753042 ± 0.000048 |
| t0 (BTJD) | 3465.01326 ± 0.00106 | 3465.01328 ± 0.00110 |
| Rp/R★ (k) | 0.0735 +0.0011 -0.0009 | 0.0859 +0.0096 -0.0074 |
| a/R★ | 19.8 +1.2 -1.4 | 20.7 +0.4 -1.2 |
| b | 0.36 +0.14 -0.23 (99.7% below 0.65) | 0.22 +0.17 -0.15 |
| T14 (h) | 9.30 +0.12 -0.08 | 9.38 ± 0.08 |
| T23 (h) | 7.85 +0.10 -0.13 | 7.77 ± 0.09 |
| Ingress / T14 | 0.078 +0.012 -0.009 | 0.086 ± 0.007 |
| Share of light from the host (D) | 1 (fixed) | 0.72 ± 0.14 (99.7% above 0.44) |
| Density, circular (g/cm³) | 0.26 ± 0.05 (95%: 0.17 to 0.32) | 0.30 +0.02 -0.05 (95%: 0.21 to 0.32) |
| Chance of a grazing geometry | 0 | 0 |
| Model depth at mid-transit (ppm) | 6,218 ± 58 | |

- The transit density is 2.5 times the TIC density (0.102 ± 0.025). The 95% lower bound, 0.17, is
  2.7 sigma above the TIC value. The SPOC DV fit of sectors 56 to 69 also gives a high density,
  0.226 ± 0.096 solar (0.32 g/cm³).
- Three causes can each explain it:
  - an eccentric orbit, with the transit near periastron. The density needs
    (1 + e sin ω) / √(1 - e²) ≈ 1.36, so e ≥ 0.30.
  - a star smaller than the TIC says. At 1.17 M☉, 0.26 g/cm³ means R★ = 1.85 R☉.
  - a host that is not the F star.
- **The method capped the duration.** The method's ephemeris fit stopped at its 8-hour limit
  (`lib.DURATIONS_H`). The true T14 is 9.30 h, and SPOC DV gives 9.10 ± 0.20 h. This is a note for any
  later report. No method change follows from it.
- The period from all 26 sectors differs from the method's period (23.752733 ± 0.000170 d) by
  1.8 sigma.

### Secondary eclipse at any phase

Box depth at every phase in steps of 0.002, for boxes of 2, 4, 6, 8, 10, 12 and 16 hours, from all
26 sectors (primary excluded). Weights come from each sector's white noise. Red noise comes from
each event's sector at that box length. See the lower two panels of `figures/fold.png`.

| Box (h) | Highest depth/error (phase) | Lowest depth/error (phase) | Depth at phase 0.5 (ppm) | 3-sigma limit, worst phase (ppm) |
|---|---|---|---|---|
| 2 | +2.75 (0.30) | -3.07 (0.59) | -55 ± 113 | 695 |
| 4 | +2.51 (0.81) | -3.20 (0.59) | -77 ± 86 | 481 |
| 6 | +2.44 (0.30) | -2.55 (0.24) | -82 ± 69 | 386 |
| 8 | +2.46 (0.30) | -2.80 (0.42) | -75 ± 58 | 334 |
| 10 | +1.93 (0.44) | -2.96 (0.42) | -44 ± 52 | 251 |
| 12 | +1.97 (0.77) | -2.98 (0.42) | -18 ± 45 | 224 |
| 16 | +1.67 (0.18) | -2.65 (0.42) | 6 ± 39 | 177 |

- **No secondary eclipse is found at any phase.** The highest positive value (+2.75) is smaller in
  size than the lowest negative value (-3.20), so both are noise.
- SPOC DV agrees. Its weak-secondary test gives 313 ± 178 ppm at its best phase (sectors 56 to 69).
- The dip at BTJD 2856.28 that the sector 57 TCE paired with this transit lies at phase 0.372. It
  measures 408 ± 203 ppm in sector 57 alone, and no dip appears at that phase in the 26 sectors.

**What a stellar companion would show.** The secondary depth is the observed depth times the ratio
of surface brightness in the TESS band (Planck photon counts over 600 to 1,000 nm, an approximation
to the TESS band). This ratio holds with or without dilution, if the F star is the star in eclipse.

| Companion Teff | Typical type (Mamajek) | Radius (Mamajek) | Expected secondary (ppm) |
|---|---|---|---|
| 3,210 K | M4V | 0.274 R☉ | 339 |
| 3,060 K | M5V | 0.196 R☉ | 258 |
| 2,930 K | M5.5V | 0.156 R☉ | 200 |
| 2,810 K | M6V | 0.137 R☉ | 155 |

- On a circular orbit the secondary falls at phase 0.5 and lasts about as long as the transit. The
  3-sigma limit there is 98 ppm (8-hour box), which excludes a companion hotter than about 2,620 K.
  That excludes an M dwarf of the transit's size, which is about 0.19 R☉ (M5V, 258 ppm, excluded at
  5.7 sigma).
- On an eccentric orbit the secondary can fall at any phase and can last a different time. The
  worst-phase limits (334 ppm at 8 hours, 251 ppm at 10 hours) do not exclude an M5V companion. At
  some orientations no secondary occurs at all.

### Transit shape

- **Flat-bottomed, not V-shaped.** T23 / T14 = 0.84. The ingress takes 7.8% of the transit. b is
  0.36 (99.7% below 0.65), and no MCMC sample is grazing (b > 1 - k).
- Odd and even transits agree. Search and hold-out: 5,273 ± 587 against 5,892 ± 183 ppm, 1.0
  sigma. All sectors: 5,620 ± 257 against 5,888 ± 181 ppm, 0.85 sigma. SPOC DV gives significance
  0.32 for its odd-even test.

### Companion radius if the light is diluted

| Host's share of the light | Rp/R★ | Radius with the TIC R★ (2.53 R☉) | Radius with R★ = 1.85 R☉ (transit density) |
|---|---|---|---|
| 1.00 (no dilution) | 0.0735 | 1.81 RJ (0.186 R☉) | 1.32 RJ |
| 0.72 (median of the free fit) | 0.0859 | 2.11 RJ | 1.55 RJ |
| 0.44 (99.7% lower bound of the free fit) | 0.109 (99.7% upper bound) | 2.69 RJ (0.276 R☉) | 1.96 RJ |

The shape limits the dilution. The host must give at least 44% of the light (99.7%). If the host
is a fainter companion star, the body is at most 0.109 times that star's radius.

### On target

- **V6 (method):** centroid shift 0.74 sigma (0.012").
- **SPOC DV, sectors 56 to 69:** the difference-image centroid is 0.88 ± 2.64" from the TIC
  position (4 images), and 1.20 ± 2.70" from the out-of-transit centroid.
- **SPOC DV, sector 57:** 0.23 ± 2.59" from the TIC position.
- **SPOC DV ghost test:** core-aperture correlation 27.7, halo-aperture correlation 1.35. The
  signal is in the core aperture, not in scattered light.
- No Gaia source lies within 30". The nearest neighbours that could make the dip are at 53.7" and
  53.9" (V2).

### Blending check (2026-12-18)

Review only. No rule, threshold or code of the method changed. The script is
`scripts/blend_check.py`. It fetched its replies on 2026-12-18 at 12:30 UTC, and it can refetch them.
The live TESS EB counts are in `tessebs_live_2026-12-18.csv`, and the numbers are in
`data/blend_check.json`.

**Result: no known eclipsing binary or variable within 10' matches the ephemeris, and the SPOC
difference-image centroid excludes every Gaia star within 2' that could make the dip. The decision
of point 6 does not change.**

**Catalogues within 10'.** VizieR is the CfA mirror.

| Catalogue | Entries within 10' |
|---|---|
| TESS EB v1.0 (VizieR J/ApJS/258/16, and the local copy of 2026-12-15) | 0 |
| TESS EB live catalogue, box RA 251.789 to 252.746 and Dec 69.440 to 69.773, with and without "in catalogue only". Also by TIC 230133616 and TIC 230131595 | 0. Controls: TrES-2 (TIC 399860444) is found by TIC and by box |
| VSX (B/vsx/vsx, version 2026-10-18) | 7, of which 2 have a period |
| Gaia DR3 `vari_eclipsing_binary` (I/358/veb) | 1 |
| ZTF periodic variables, Chen et al. 2020 (J/ApJS/249/18, table2) | 2 |
| ZTF suspected variables, same catalogue (table3) | 5, with periods and no epoch |
| ASAS-SN variable stars (II/366/catv2021) | 1 |

The only eclipsing binary is NSVS 1081835, a W UMa star (EW) 8.2' away. It is TIC 230131595 and
Gaia DR3 1649248200210803712, and it is in VSX, Gaia DR3, ZTF and ASAS-SN. Its period is 0.37572 d.
VSX gives 0.316166 d, from NSVS, and no epoch.

**Ephemeris test** (Coughlin et al. 2014, AJ 147, 119, section 3.2). ΔP′ and ΔT′ are the period and
epoch differences as fractions of the shorter period, after the period ratio. σ = √2 erfcinv(Δ′). A
match needs σP ≥ 3.5 and σT ≥ 2.0. Each object was tested at P/P_cat = 1, 2, 1/2, 3, 1/3, 3/2 and 2/3,
and at the nearest integer ratio. For 3/2 and 2/3 the epoch offset is in units of P/3 and P/2, since
events of both can coincide only at those offsets. The transit ephemeris is P = 23.753045 d and BJD
2460465.01326. Catalogue epochs in HJD were not converted to BJD, since the difference (about a
minute) is far below the tolerance.

| Object | Catalogue | Distance | Type | P (d) | Nearest integer ratio | σP | σT | Match |
|---|---|---|---|---|---|---|---|---|
| ZTF J164936.66+693259.1 | VSX and ZTF | 4.4' | BY Dra | 0.8353954 | 28 (P/P_cat = 28.43) | 0.78 | 1.22 | No |
| NSVS 1081835 | VSX | 8.2' | EW | 0.316166 | 75 (75.13) | 1.52 | no epoch | No |
| Gaia DR3 1649248200210803712 (same star) | Gaia DR3 | 8.2' | EB, two Gaussians | 0.3757147 | 63 (63.22) | 1.22 | 1.67 | No |
| ZTF J164823.95+692859.9 (same star) | ZTF | 8.2' | EW | 0.3757178 | 63 (63.22) | 1.23 | 0.84 | No |
| ASASSN-V J164823.95+692900.9 (same star) | ASAS-SN | 8.2' | EW | 0.37572 | 63 (63.22) | 1.23 | 1.19 | No |
| 5 suspected variables, g and r periods | ZTF table3 | 1.9' to 9.4' | none | 0.611 to 1.044 | 23 to 39 | 0.95 to 1.46 | no epoch | No |

- At the ratios 1 to 3, σP is 0 for every object. The catalogue periods are 23 to 75 times shorter
  than the transit period.
- The other 5 VSX entries have no period and cannot be tested. They are Gaia DR3 classes L, ROT, RS
  and DSCT|GDOR|SXPHE (2), 4.8' to 9.4' away.
- The suspected variable at 1.9' (ZTF J164910.21+693814.4) is Gaia DR3 1649273458914355840 (TIC
  230133628), the last star in the next table. Its periods are near 1 d (g, log FAP -5.3) and 0.611
  d (r, log FAP -0.96).

**Gaia DR3 stars within 2'.** Gaia DR3 (VizieR I/355/gaiadr3) gives 22 stars besides the target.
Tmag comes from TIC 8.2, matched by the Gaia source ID. A star fully eclipsed removes all its flux,
so it can make the dip only if its flux is at least 0.006218 times the target's flux. That means
Tmag 17.72 or brighter (target Tmag 12.20). The depth needed is 6,218 ppm × F_target / F_star. This
ignores how much of the star's light falls in the aperture, so it lists more stars, not fewer.

**Centroid.** The SPOC DV difference image (sectors 56 to 69) puts the source at RA 0.63 ± 2.55" and
Dec -0.62 ± 2.59" from the TIC position, 0.88 ± 2.64" on the sky. Each star's distance from that
source is divided by 2.64". The offset was applied with both signs, and the smaller distance is kept.

| Gaia DR3 | TIC | Distance (") | G | Tmag | Depth needed | Distance from the DV source (σ) | Excluded by the centroid |
|---|---|---|---|---|---|---|---|
| 1649273355835139584 | 230133621 | 53.5 | 14.99 | 14.51 | 5.2% | 20.1 | Yes |
| 1649273076661606528 | 230133614 | 53.6 | 18.11 | 16.90 | 47.2% | 20.0 | Yes |
| 1649273321475400576 | 230131556 | 84.1 | 16.09 | 15.48 | 12.7% | 31.6 | Yes |
| 1649273424554616576 | 230131553 | 89.6 | 12.52 | 12.30 | 0.68% | 33.7 | Yes |
| 1649273287115660672 | 230131561 | 115.0 | 16.47 | 15.78 | 16.8% | 43.5 | Yes |
| 1649273458914355840 | 230133628 | 115.9 | 14.78 | 14.17 | 3.8% | 43.8 | Yes |

- TIC 230131553 is almost as bright as the target and needs only a 0.68% eclipse. The centroid
  excludes it at 33.7σ.
- The other 16 stars are too faint to make the dip. 14 have TIC Tmag 17.74 to 20.66. The brightest of
  them, TIC 230133623 (Tmag 17.74, 91.6"), would need 102%.
- 2 stars have no TIC entry (G 21.04 and 20.84, BP-RP 1.24 and 1.61). They would need G - Tmag of
  3.3 and 3.1 mag. The TIC stars within 2' with BP-RP 1.2 to 1.7 have G - Tmag of 0.17 to 1.09.
- The centroid also excludes all 16, at 20.8σ or more.
- With an error 5 times larger (13.2"), the nearest star is still 4.0σ from the source.
- The method's V2 test used G-band flux within 2.5' and flagged 12 stars, 53.7" to 149.6" away. This
  check uses Tmag within 2'. No Gaia star lies nearer than 53.5".

## 4. Point 4, a written reason for each flag

| Flag | Reason that the flag does not explain the signal | Met |
|---|---|---|
| V2, 12 neighbours could make the dip | All 12 lie 53.7" to 149.6" away. The SPOC difference image puts the source 0.88 ± 2.64" from the star, which excludes 53.7" at about 20 sigma. The method's centroid shift is 0.74 sigma. No Gaia source lies within 30". | Yes |
| V3, RUWE 3.79 | **No reason can be written.** Gaia shows an unresolved companion (RUWE 3.79, excess noise at significance 172) and RV variation that meets the Katz et al. (2023) rule. A companion star can dilute the transit (the host may give as little as 44% of the light) or can itself be the body in transit. | **No** |
| Per-transit depths disagree | The excess scatter (550 ppm rms) equals the SAP to PDCSAP difference of the same transits (572 ppm rms). The worst transits (sectors 73, 54, 83 epoch 5) have visible systematics or partial coverage. The differences do not follow the dilution corrections and show no trend over 2021 to 2024. The flag shows data systematics, not a changing eclipse. | Yes |
| V9, TCE not yet reviewed (FFI TCE) | SPOC found the signal. The TESS-SPOC FFI search of sectors 56 to 69 gave a TCE at P 23.757 d, epoch BTJD 2847.434 (26 cycles before t0), MES 41.9, depth 6,371 ± 131 ppm. Its DV file says `suspectedEclipsingBinary="false"`, and its odd-even, ghost and centroid tests agree with a transit on the star. The flag concerns review by the TOI team, which is not documented for FFI TCEs. The sector 57 TCE (P 14.90 d) pairs this transit with a noise dip (see "Secondary eclipse"). | Yes |
| V10, no TOI though QLP searched the star | QLP's thresholds and rejections are not public, so the absence of a TOI cannot be explained here. The flag concerns the TOI process, not the source of the signal. Note that the signal has had a SPOC TCE since the sectors 56 to 69 search, and QLP SNR 41.5 in sectors 73 to 84, without a TOI. | Yes |

**Point 4 is not met, since V3 has no reason.**

**A note on the rules, with no change made.** "Candidate" says "So a candidate is always below
SPOC's 7.1 threshold where SPOC searched (V9 rule 2)". That holds only when no TCE matches. Here
V9 rule 1 matched an FFI TCE, so V9 rule 2 did not run. This candidate is a SPOC detection at MES
41.9.

## 5. Figures

- `figures/fold.png`: all 26 sectors folded, with the no-dilution model and residuals. Then the
  whole orbit in 1-hour bins, and the secondary search at every phase.
- `figures/transits.png`: each of the 23 PDCSAP transits, with SAP flux and the global model.
- `figures/depth_per_sector.png`: depth per sector and per transit, with CROWDSAP and FLFRCSAP per
  sector.

## Recommendation for point 6

**Likely eclipsing binary or blend. Do not agree at point 6 now.**

**For a planet:**
- The transit is flat-bottomed and not grazing (b < 0.65 at 99.7%).
- No secondary appears at phase 0.5. This excludes, on a circular orbit, any companion hotter than
  about 2,620 K if the F star is the star in eclipse.
- Odd and even depths agree (0.85 sigma).
- The source is on the star. The SPOC difference image, the method's centroid and the ghost test
  all agree.
- The transit repeats with stable shape over 2021 to 2024 (23 transits). The hold-out and QLP
  depths agree.
- SPOC DV did not mark it as a suspected eclipsing binary.

**For an eclipsing binary or blend:**
- Gaia RVS shows RV variation at p = 2.8e-7, with a robust amplitude of 37.8 km/s. A planet gives at
  most 0.82 km/s here. A companion of 0.15 to 0.2 M☉ gives K = 9 to 12 km/s, and such an M dwarf has
  about the radius in transit (0.19 R☉).
- The transit density is 2.5 times the TIC density. An eccentric orbit (e ≥ 0.30) explains this, and
  on such an orbit the secondary of an M5V companion can miss phase 0.5 and stay below the limits at
  other phases.
- The radius is 1.81 RJ with the TIC stellar radius, larger than most warm Jupiters at 23.75 d. It
  could reach 2.69 RJ if the light is diluted.
- RUWE 3.79 shows a further unresolved companion, which can dilute the transit or host it.
- The signal has been a SPOC TCE since the sectors 56 to 69 search (MES 41.9), and QLP saw it at
  SNR 41.5, yet it is not a TOI. Why is not public.

**Why not "undecided":** one picture explains every fact against a planet. That picture is an M
dwarf on an eccentric 23.75-day orbit around the F star, in a system with a further companion. The planet
picture needs a second cause for the Gaia RV variation. The photometry alone cannot decide between
the two.

**What would decide it** (not done, and nothing was requested or submitted):
- Two or three spectra spread over the orbit. A K of several km/s in phase with the transit shows
  an eclipsing binary. Two sets of lines show a blended pair.
- High-resolution imaging, for the companion behind the RUWE.
