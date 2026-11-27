# L009_R3_MOONFRAME_close: Round 3: one Moon-contaminated exposure, 2.1 sigma, mundane cause

- **Finding ID**: `F-3885323971121898880-20261127-R3-MOONFRAME`
- **Target**: `3885323971121898880`
- **Automated Check / Vetting Rule**: `oddstar.io.neowise_bulk.bin_neowise_visits with exposure_cut_settings(cfg)`
- **Linked Test**: `tests/test_neowise_bulk.py::test_one_moon_exposure_is_not_a_visit_and_a_short_visit_is_dropped`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Round 3 reproduced W2 12.675 +/- 0.174 in exposure 56796r/046 against 12.305 for the other 20 visits, found the Moon 5.8 degrees away and about half lit, and found the other stars of the exposure fainter in W2 by 0.12 to 0.37 mag.

## Generic Lesson
Same generic check as L009_single_moon_exposure_counted_as_visit: a Moon-flagged exposure is dropped, and a single exposure can no longer stand as a visit.

## Automation & Regression Test
Enforced via `oddstar.io.neowise_bulk.bin_neowise_visits with exposure_cut_settings(cfg)` and verified in `tests/test_neowise_bulk.py::test_one_moon_exposure_is_not_a_visit_and_a_short_visit_is_dropped`.
