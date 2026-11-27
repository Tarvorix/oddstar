# L009_R3_FLAGGAP_close: Round 3: cc_flags and ph_qual do not flag the exposure, moon_masked does

- **Finding ID**: `F-3885323971121898880-20261127-R3-FLAGGAP`
- **Target**: `3885323971121898880`
- **Automated Check / Vetting Rule**: `oddstar.io.neowise_bulk.moon_masked_flag + bin_neowise_visits (frame_cuts.n_moon_masked_unknown)`
- **Linked Test**: `tests/test_neowise_bulk.py::test_moon_masked_flag_reads_both_bands_and_numeric_forms`
- **Additional Tests**: `tests/test_neowise_bulk.py::test_a_fetch_without_the_moon_column_is_a_failed_fetch_in_search_and_in_vetting`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Round 3 found cc_flags 0 and ph_qual AB for the exposure; only moon_masked, the sky level, the S/N and the exposure count show the problem. The pipeline read none of those.

## Generic Lesson
Same generic check as L009_single_moon_exposure_counted_as_visit: the pipeline now reads moon_masked (both bands, string or numeric form) and counts rows that lack the column instead of treating them as clean.

## Automation & Regression Test
Enforced via `oddstar.io.neowise_bulk.moon_masked_flag + bin_neowise_visits (frame_cuts.n_moon_masked_unknown)` and verified in `tests/test_neowise_bulk.py::test_moon_masked_flag_reads_both_bands_and_numeric_forms`.
