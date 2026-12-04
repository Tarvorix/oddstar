# L012_variation_follows_scan_direction: An infrared variation that is an offset between the two halves of the year follows the scan, not the star

- **Finding ID**: `F-5764277364604024960-20261204-R2-SEASONSPLIT`
- **Related findings (addressed, not closed)**: `F-5764277364604024960-20261204-R1-NEOSEASON`, `F-5764277364604024960-20261204-R3-SCANPARITY`, `F-5764277364604024960-20261204-R2-LATENT`
- **Target**: `5764277364604024960`
- **Automated Check / Vetting Rule**: `oddstar.vet.lc_checks._scan_direction (systematics_window fails when the variation is an offset between the two halves of the year)`
- **Linked Test**: `tests/test_neowise_scan_direction.py::test_offset_between_the_halves_of_the_year_fails`
- **Additional Tests**: `tests/test_neowise_scan_direction.py::test_a_change_of_the_star_is_not_an_offset`, `tests/test_neowise_scan_direction.py::test_offset_on_top_of_a_change_of_the_star_passes`, `tests/test_neowise_scan_direction.py::test_small_offset_or_few_visits_is_not_judged`, `tests/test_neowise_scan_direction.py::test_vetting_rejects_the_star`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
DR4 halo batch 1 put Gaia DR4 5764277364604024960 (LP 606-59) at Tier B for a NEOWISE variation (reduced chi-square 15.71 in W1 and 14.36 in W2 over 21 visits) with all seven checks passed. The eleven spring visits average 4.381 mJy in W1 and 2.363 mJy in W2, the ten November visits 5.010 and 2.711 mJy, and within a half of the year the scatter is no larger than the quoted errors. Three review rounds found the same two levels in the archive rows; round 2 found the cause: HD 77353 (W1 = 2.15, saturated) lies 41.6 arcmin from the star along the scan, one frame step, and is in the frame taken just before the star's frame in 127 of 142 November exposures and in none of 147 spring exposures, so its afterimage lies on the star in November only. systematics_window passed because the ten comparison stars are steady; neighbour_signal passed because the positions follow the star's proper motion.

## Generic Lesson
WISE sees a star twice a year, half a year apart, and scans it in opposite directions. Anything that depends on the scan (the afterimage of a bright star exposed just before, a diffraction spike, light of a neighbour) adds flux in one direction only, and the visit fluxes take two levels. Comparison stars cannot show it: the artifact is at one place on the detector. The visits are now split by the time of year, and systematics_window fails when the halves differ by 5 sigma in W1 or W2 and the star is not flagged once each half's median is removed. A trend, a step, a fading and a change in one visit are in both halves alike and are left. On the 118 stars the stored live runs flagged, two have halves 5 sigma apart, one of them is not flagged without the offset, and one verdict changes. The rule sees the two levels, not their cause: the pipeline still does not look for a saturated star one frame step along the scan.

## Automation & Regression Test
Enforced via `oddstar.vet.lc_checks._scan_direction (systematics_window fails when the variation is an offset between the two halves of the year)` and verified in `tests/test_neowise_scan_direction.py::test_offset_between_the_halves_of_the_year_fails`.
