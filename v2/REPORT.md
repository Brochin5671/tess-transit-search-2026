# TESS transit search v2: no planet candidate in 7,780 M dwarfs

## Result

I searched 7,780 M dwarfs for transiting planets and found no candidate. 18 signals passed the detection threshold (SNR 10.74), and 10 of them were rejected. 5 are flagged, since nothing rejected them but they do not meet every point for a candidate. SIMBAD was offline, so 3 signals have no final outcome, and one of these (TIC 76250843) also waits for Gaia. None of the 3 could become a candidate, since none passes the held-out sector check.

One signal led to TIC 265143271, a candidate four-star system with a probable eclipsing pair.

## Stars searched

I selected 7,816 stars cooler than 3,900 K and smaller than 0.7 solar radii. Each has TESS-SPOC full-frame light curves in at least 2 consecutive sectors between 56 and 86. Stars with a 2-minute light curve or a known planet or candidate were left out.

- **Sectors searched:** 6,164 stars have 2 sectors, 1,072 have 3 to 5 and 580 have 6 or more.
- **Held-out sector:** one more sector of each star was kept aside to check a signal.
- **Periods:** 0.5 d to a third of the time covered, and never over 40 d.
- **Errors:** 36 stars could not be searched. 23 have no light curve on MAST, and 13 have a sector with a flux median of zero or less.

The rules were fixed before the first test. That test recovered 31 of 138 known planets, so I used the one change round that the rules allow. Every change is dated in `RULES_V2.md`.

## What the search misses

The final tests used stars kept in reserve. Both recovery targets were missed, so these stars may still have planets.

| Test | Result | 95% interval | Target |
|---|---|---|---|
| Known planets recovered | 76 of 143 (53%) | 45% to 61% | 90% or more |
| Injected transits recovered, SNR of 10 or more | 554 of 714 (78%) | 74% to 80% | 80% or more |
| Known eclipsing binaries that would pass as planets | 0 of 299 (0%) | 0% to 1.3% | 5% or less |

| SNR of the injected transit | Recovered |
|---|---|
| 4 to 7 | 0 of 242 |
| 7 to 10 | 4 of 242 |
| 10 to 15 | 229 of 358 |
| 15 to 20 | 325 of 356 |

- **False alarms:** the limit was 3. The count is 3 of 599 stars if the one star that failed to load is left out, or 4 of 600, over the limit, if it counts as a false alarm.
- **Known planets:** 45 of the 67 missed are too weak for the threshold.
- **Older SNR scale:** with the flat-bottom depth of the transit, 558 of 825 injections (68%) were recovered.
- **Periods near TESS's 13.7 d orbit and twice that** (12.74 to 14.66 d and 25.48 to 29.32 d): recovery is 11.2 points below the rest, inside the limit of 15, but it rests on 15 injections. On the older scale it is 15.4 points below, over the limit.
- **Known eclipsing binaries:** those in the test are mostly hotter than M dwarfs.
- **Noise signals:** the false-alarm rate predicts 39 (13 to 114), and the search gave 18 signals in all. So the estimate is probably too high, and I do not know why.
- **Bug after the search:** its fix moved the injections from 555 to 554 and changed no outcome of the search.

## The 18 signals

| TIC | Period (d) | SNR | Outcome | Reason |
|---|---|---|---|---|
| 233684011 | 14.567 | 14.7 | Flagged | The dips come from a known binary 88 arcsec away, TIC 233684019 |
| 265143263 | 0.789 | 13.5 | Flagged | The dips come from TIC 265143271, 68 arcsec away |
| 246966843 | 5.548 | 12.6 | Flagged | The period is not exact enough to test the held-out sector |
| 41362286 | 31.361 | 11.5 | Flagged | The period is not exact enough to test the held-out sector, and the false-positive calculation (TRICERATOPS) could not finish |
| 233495629 | 24.242 | 11.0 | Flagged | The dips are too weak to test in the held-out sector |
| 237911080 | 0.823 | 47.3 | Unavailable | SIMBAD was offline. The dips come from TIC 237911081, 64 arcsec away, whose period is published |
| 219494823 | 0.643 | 16.8 | Unavailable | SIMBAD was offline |
| 76250843 | 2.221 | 11.9 | Unavailable | Gaia and SIMBAD were offline, so most checks did not run |
| 323815440 | 10.503 | 388.9 | Rejected | A published eclipsing binary. Its velocities are too large for a planet |
| 310352068 | 1.732 | 60.1 | Rejected | It has a second eclipse. The dips come from a known binary 64 arcsec away, NSVS 5109733 |
| 149219732 | 1.123 | 41.1 | Rejected | No dip in the held-out sector. The dips come from a known binary 90 arcsec away |
| 235596068 | 4.801 | 40.8 | Rejected | It has two sets of dips, and the shallower is over 100 times too deep for a planet passing behind its star |
| 337026120 | 7.529 | 38.9 | Rejected | SPOC did not report this period, though the dips are strong enough |
| 302366928 | 20.915 | 16.0 | Rejected | No dip in a second light curve (QLP) |
| 231018127 | 9.365 | 14.5 | Rejected | Odd and even dips differ in depth, QLP shows no dip, and SPOC did not report it |
| 141914949 | 19.514 | 14.0 | Rejected | The dip lies toward a neighbour 14 arcsec away. QLP and the held-out sector show no dip |
| 171522297 | 5.384 | 13.1 | Rejected | SPOC did not report this period, though the dips are strong enough |
| 441540727 | 2.224 | 12.1 | Rejected | SPOC did not report this period, though the dips are strong enough |

## TIC 265143271

I measured this star after the search, outside the fixed rules, from the 3 × 3 TESS pixels centred on it.

| TIC 265143271 | |
|---|---|
| Period | 1.57866 ± 0.00004 d |
| Deeper eclipse | at least 3.79 ± 0.05%, at BTJD 3127.5479 ± 0.0002 |
| Shallower eclipse | at least 3.02 ± 0.12% |
| Other orbits (Gaia DR4) | 8.8790 ± 0.0003 d and 766.5 ± 6.9 d |
| Wide companion (Gaia DR4) | 2.26 ± 0.15 solar masses, 0.21 ± 0.03 of the primary's light |

SPOC detected the dips first, at 0.789 d, half the period. The depths are lower limits, since other stars share the pixels. Gaia gives the companion on the wide orbit 2.3 solar masses but only a fifth of the primary's light. Gaia flags this mass with two quality warnings. One normal star that heavy would be far brighter, so a close pair fits better. If the eclipsing pair is that companion, the system has four stars. An eclipse timing test of that idea was inconclusive.

Several catalogues list the star as a binary, and Kostov et al. (2025) include it among about 900,000 unvetted stars with eclipse-like features. I did not find the eclipse period in any of the lists I checked. VizieR (CfA mirror, 30 arcsec) shows no eclipse period for it, and found the control NSVS 5109733. I could not find Pawar et al. (2027), which the TESS EB catalogue cites and which may already give it.

## Other binaries

At least 7 of the 18 signals come from eclipsing binaries or probable ones, and 5 of those lie outside the searched star.

- **TIC 323815440** was published by Oddo et al. (2026), and [Ruturaj Bhosale's Skydex entry](https://skydex.org/gaia-dr4-red-dwarf-eclipsing-pairs-masses) gives its masses. Gaia DR4 also gives it an orbit of 1,458 ± 51 d, so it may have a third star. Kostov et al. (2025) include it among about 900,000 unvetted stars with eclipse-like features.
- **TIC 235596068** may be a binary, or a neighbour 4 arcsec away may cause its dips. Kostov et al. (2025) include it among the same unvetted stars.

The rules planned separate lists for binaries. All 18 signals are in `search_signals.csv` instead.

## Limits

- The held-out sector could not test 13 of the 18 signals.
- One cleaning step can change a dip next to a gap in the data. Without it, 5 of the 18 signals fall below the threshold (TIC 76250843, 171522297, 441540727, 233495629 and 246966843).
- The pixel check passed all 5 signals that come from another star 64 to 90 arcsec away.
- The check for a second eclipse looks only half an orbit later. It missed those of TIC 235596068 and 323815440.
- Only 10 candidates of NEMESIS II were public, so the search could compare with those alone.

## Credits

- **Data:** NASA TESS, TESS-SPOC (Caldwell et al. 2020), QLP, ESA Gaia, MAST, ExoFOP, the TESS EB catalogue, VSX, ASAS-SN, SIMBAD and VizieR.
- **Tools:** Transit Least Squares, lightkurve, wotan, LEO-vetter (Kunimoto et al. 2025) and TRICERATOPS.
- **Earlier detections:** SPOC for the dips of TIC 265143271, and Pawar et al. (2027), as cited by the TESS EB catalogue, for the period of TIC 237911081.
