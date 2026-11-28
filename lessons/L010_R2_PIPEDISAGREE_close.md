# L010_R2_PIPEDISAGREE_close: Round 2: light-curve products with other background treatments disagree on the dip

- **Finding ID**: `F-6780526790741016576-20261128-R2-PIPEDISAGREE`
- **Target**: `6780526790741016576`
- **Automated Check / Vetting Rule**: `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')`
- **Linked Test**: `tests/test_search_dip_background.py::test_systematics_window_fails_the_background_dip_that_both_extractions_show`
- **Additional Tests**: `tests/test_search_dip_background.py::test_vetting_rejects_the_star_instead_of_leaving_it_open`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
For the same cadences other FFI products give depths from an 18% brightening to a 15% dip. The two extractions the pipeline compares (QLP and its own annulus-median aperture photometry) agree with each other because they share the background error.

## Generic Lesson
Agreement of two extractions that subtract a background estimated around the star does not test that background. pipeline_agreement now says so in its note, and systematics_window measures the box in a way that separates the star's light from a flux per pixel (see L010_dip_from_subtracted_background).

## Automation & Regression Test
Enforced via `oddstar.vet.lc_checks.search_dip_background (systematics_window fails on verdict 'background')` and verified in `tests/test_search_dip_background.py::test_systematics_window_fails_the_background_dip_that_both_extractions_show`.
