# L010_R3_BKGART_close: Round 3: with a local background the dip is 0.26%, not 3.4%

- **Finding ID**: `F-6780526790741016576-20261128-R3-BKGART`
- **Target**: `6780526790741016576`
- **Automated Check / Vetting Rule**: `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')`
- **Linked Test**: `tests/test_search_dip_background.py::test_background_error_grows_with_the_aperture_and_a_dimming_does_not`
- **Additional Tests**: `tests/test_search_dip_background.py::test_systematics_window_fails_the_background_dip_that_both_extractions_show`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Round 3 found a background bump of +57 e/s per pixel at BTJD 1342.43 to 1342.85 and, with a plane fitted to the local background, a depth of 0.26 +/- 0.09% in place of 3.4%; the same procedure recovers an injected 3.7% dip at 3.1%.

## Generic Lesson
Same generic check as L010_dip_from_subtracted_background: the part of the dip that follows the star's light is measured apart from a flux per pixel (0.0050 +/- 0.0015 for this box), and a box with a background rise whose star part is absent fails systematics_window.

## Automation & Regression Test
Enforced via `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')` and verified in `tests/test_search_dip_background.py::test_background_error_grows_with_the_aperture_and_a_dimming_does_not`.
