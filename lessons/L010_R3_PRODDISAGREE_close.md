# L010_R3_PRODDISAGREE_close: Round 3: only the QLP product shows the 3.4% dip

- **Finding ID**: `F-6780526790741016576-20261128-R3-PRODDISAGREE`
- **Target**: `6780526790741016576`
- **Automated Check / Vetting Rule**: `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')`
- **Linked Test**: `tests/test_search_dip_background.py::test_background_error_grows_with_the_aperture_and_a_dimming_does_not`
- **Additional Tests**: `tests/test_search_dip_background.py::test_systematics_window_fails_the_background_dip_that_both_extractions_show`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Round 3 found the products of the same sector to disagree on depth (0 to 3.4%) and shape; only QLP shows 3.4%, and its minimum is one cadence.

## Generic Lesson
Same generic check as L010_R2_PIPEDISAGREE_close: the pipeline no longer takes the agreement of QLP with its own annulus-median extraction as a test of the background; the box is measured in four apertures and fails when a background rise explains it.

## Automation & Regression Test
Enforced via `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')` and verified in `tests/test_search_dip_background.py::test_background_error_grows_with_the_aperture_and_a_dimming_does_not`.
