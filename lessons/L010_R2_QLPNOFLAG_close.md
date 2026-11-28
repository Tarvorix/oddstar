# L010_R2_QLPNOFLAG_close: Round 2: QLP leaves the high-background cadences at QUALITY 0

- **Finding ID**: `F-6780526790741016576-20261128-R2-QLPNOFLAG`
- **Target**: `6780526790741016576`
- **Automated Check / Vetting Rule**: `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')`
- **Linked Test**: `tests/test_search_dip_background.py::test_systematics_window_fails_the_background_dip_that_both_extractions_show`
- **Additional Tests**: `tests/test_search_dip_background.py::test_extraction_measures_the_star_in_concentric_apertures`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
All 14 cadences of the dip have QUALITY 0 in the QLP file, so the quality cut of the search and of the vetting keeps them. Round 2 asked for a background-excursion or multi-aperture depth test.

## Generic Lesson
Same generic check as L010_dip_from_subtracted_background: the quality flag is not relied on. The background rise is measured at the box against its own segment and the depth is measured in four apertures; both are stored in the evidence of systematics_window.

## Automation & Regression Test
Enforced via `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')` and verified in `tests/test_search_dip_background.py::test_systematics_window_fails_the_background_dip_that_both_extractions_show`.
