# L009_R2_COMPSTARS_close: Round 2: other stars in the same exposure scatter as much, and the comparison check did not see it

- **Finding ID**: `F-3885323971121898880-20261127-R2-COMPSTARS`
- **Target**: `3885323971121898880`
- **Automated Check / Vetting Rule**: `oddstar.io.optical_timeseries.build_neowise_comparison(exclude_moon_masked=...) called from enrich_star_live_for_vetting`
- **Linked Test**: `tests/test_neowise_bulk.py::test_comparison_stars_drop_moon_masked_exposures`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Round 2 found 13 stars of similar brightness in the exposure scattering by 0.53 mag in W2, 31 per cent of them off by at least 0.37 mag, with no W1 shift. systematics_window had passed: its ensemble is a median of visit medians of field stars and came out steady (0.039 mag against 0.408 mag for the target).

## Generic Lesson
Same generic check as L009_single_moon_exposure_counted_as_visit: the field stars of the systematics_window ensemble lose their Moon-flagged detections, so the ensemble is built from the exposures the target is built from.

## Automation & Regression Test
Enforced via `oddstar.io.optical_timeseries.build_neowise_comparison(exclude_moon_masked=...) called from enrich_star_live_for_vetting` and verified in `tests/test_neowise_bulk.py::test_comparison_stars_drop_moon_masked_exposures`.
