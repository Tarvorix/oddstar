# L009_R2_MOONSKY_close: Round 2: the deviating exposure is Moon-affected with a sky level 16 times normal

- **Finding ID**: `F-3885323971121898880-20261127-R2-MOONSKY`
- **Target**: `3885323971121898880`
- **Automated Check / Vetting Rule**: `oddstar.io.neowise_bulk.bin_neowise_visits with exposure_cut_settings(cfg)`
- **Linked Test**: `tests/test_neowise_bulk.py::test_one_moon_exposure_is_not_a_visit_and_a_short_visit_is_dropped`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Round 2 measured moon_masked 11, W2 sky 801 against about 50, W2 S/N 6.2 and an offset of 2.1 sigma for the exposure behind the flagged jump; the star's 25 Moon-flagged exposures scatter by 0.34 mag in W2 against 0.06 mag for the clean ones.

## Generic Lesson
Same generic check as L009_single_moon_exposure_counted_as_visit: exposures whose moon_masked flags W1 or W2 are dropped before visits are formed.

## Automation & Regression Test
Enforced via `oddstar.io.neowise_bulk.bin_neowise_visits with exposure_cut_settings(cfg)` and verified in `tests/test_neowise_bulk.py::test_one_moon_exposure_is_not_a_visit_and_a_short_visit_is_dropped`.
