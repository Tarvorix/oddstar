# L009_R2_QUALCUTS_close: Round 2: the measurement needs exposure cuts and a minimum number of exposures per visit

- **Finding ID**: `F-3885323971121898880-20261127-R2-QUALCUTS`
- **Target**: `3885323971121898880`
- **Automated Check / Vetting Rule**: `oddstar.io.neowise_bulk.bin_neowise_visits with exposure_cut_settings(cfg)`
- **Linked Test**: `tests/test_neowise_bulk.py::test_survey_fetch_asks_for_the_moon_column_and_applies_the_cuts`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Round 2 noted that keeping only moon_masked 00 exposures leaves no measurement at 2023.9 and asked for Moon-affected exposures to be dropped and for several exposures per visit before a visit-level change counts.

## Generic Lesson
Same generic check as L009_single_moon_exposure_counted_as_visit: the Moon cut and neowise_min_frames_per_visit (8) are config values read by the search and by vetting; the survey fetch asks for the moon_masked column.

## Automation & Regression Test
Enforced via `oddstar.io.neowise_bulk.bin_neowise_visits with exposure_cut_settings(cfg)` and verified in `tests/test_neowise_bulk.py::test_survey_fetch_asks_for_the_moon_column_and_applies_the_cuts`.
