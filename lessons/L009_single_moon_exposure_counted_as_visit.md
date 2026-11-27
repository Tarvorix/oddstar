# L009_single_moon_exposure_counted_as_visit: One Moon-affected exposure was counted as a visit and flagged as an infrared jump

- **Finding ID**: `F-3885323971121898880-20261127-R2-SINGLEFRAME`
- **Related findings (addressed, not closed)**: `F-3885323971121898880-20261127-R2-MOONSKY`, `F-3885323971121898880-20261127-R2-QUALCUTS`, `F-3885323971121898880-20261127-R3-MOONFRAME`, `F-3885323971121898880-20261127-R3-FLAGGAP`, `F-3885323971121898880-20261127-R2-COMPSTARS`
- **Target**: `3885323971121898880`
- **Automated Check / Vetting Rule**: `oddstar.io.neowise_bulk.bin_neowise_visits with exposure_cut_settings(cfg) (channels.ir_timedomain.neowise_exclude_moon_masked, neowise_min_frames_per_visit)`
- **Linked Test**: `tests/test_neowise_bulk.py::test_one_moon_exposure_is_not_a_visit_and_a_short_visit_is_dropped`
- **Additional Tests**: `tests/test_neowise_bulk.py::test_survey_fetch_asks_for_the_moon_column_and_applies_the_cuts`, `tests/test_neowise_bulk.py::test_moon_masked_flag_reads_both_bands_and_numeric_forms`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
ir_timedomain flagged Gaia DR3 3885323971121898880 for a W2 jump of S/N 8.75 (halo batch 5, config 1.13.0) and fusion put it at Tier C. Three review rounds found the visit of 2023.93 to be the single NEOWISE exposure 56796r/046: moon_masked 11, 5.8 degrees from the Moon, W2 sky 801 against about 50, W2 12.675 +/- 0.174 against a median of 12.306 (2.1 sigma). The pipeline kept every exposure with qual_frame > 0, formed a visit from any number of exposures and gave a one-exposure visit the 2 per cent error floor of a full visit. cc_flags and qual_frame did not flag the exposure.

## Generic Lesson
A visit-level change must rest on a full visit of exposures that pass the survey's own contamination flags. Exposures whose moon_masked flags W1 or W2 are dropped and a visit left with fewer than neowise_min_frames_per_visit (8) exposures is dropped whole, in the search and in vetting alike, with the dropped exposures and visits on record in neowise.frame_cuts. Thresholds of this kind are measured on real exposures before they are fixed (370,600 exposures of halo batch 5: configs/CHANGELOG.md 1.15.0).

## Automation & Regression Test
Enforced via `oddstar.io.neowise_bulk.bin_neowise_visits with exposure_cut_settings(cfg) (channels.ir_timedomain.neowise_exclude_moon_masked, neowise_min_frames_per_visit)` and verified in `tests/test_neowise_bulk.py::test_one_moon_exposure_is_not_a_visit_and_a_short_visit_is_dropped`.
