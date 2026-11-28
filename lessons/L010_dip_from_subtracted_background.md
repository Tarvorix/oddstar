# L010_dip_from_subtracted_background: A TESS dip whose depth grows with the aperture is an error of the subtracted sky background

- **Finding ID**: `F-6780526790741016576-20261128-R2-BKGAPSCALE`
- **Target**: `6780526790741016576`
- **Automated Check / Vetting Rule**: `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')`
- **Linked Test**: `tests/test_search_dip_background.py::test_systematics_window_fails_the_background_dip_that_both_extractions_show`
- **Additional Tests**: `tests/test_search_dip_background.py::test_background_error_grows_with_the_aperture_and_a_dimming_does_not`, `tests/test_search_dip_background.py::test_vetting_rejects_the_star_instead_of_leaving_it_open`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Halo batch 7 left the star at Tier C for a 3.7% box of 6 hours in TESS sector 1 (S/N 22.9). The sky background of the whole field rose for about 7 hours. QLP and the pipeline's TESScut extraction both over-subtracted it (0.0326 and 0.0335), so pipeline_agreement passed; the background under the aperture was higher by 1.01 times the star's flux but 3.47 sigma of the sector's background, so systematics_window passed. The depth is 0.019, 0.033, 0.052 and 0.072 in apertures of 3, 8, 19 and 39 pixels.

## Generic Lesson
Two light-curve extractions that both subtract a background estimated around the star agree on a dip that is an error of that background, and a background test scaled to the whole sector misses a rise that is small against a sector of strongly varying background. The box the search flagged is now measured against the rest of its own segment: whether the annulus background rose (5 sigma of that reference and 0.25 x the depth), and whether the missing flux follows the star's light or the number of pixels in four concentric apertures (1.0, 1.6, 2.5 and 3.5 px). A box with a rise whose missing flux follows the pixels fails systematics_window; a rise whose growth cannot be measured holds the check at not_evaluated.

## Automation & Regression Test
Enforced via `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')` and verified in `tests/test_search_dip_background.py::test_systematics_window_fails_the_background_dip_that_both_extractions_show`.
