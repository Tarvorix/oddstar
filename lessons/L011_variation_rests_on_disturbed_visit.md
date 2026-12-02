# L011_variation_rests_on_disturbed_visit: An infrared variation that is gone without the visits in which the field stars are off is not the star's

- **Finding ID**: `F-3640829453104176256-20261202-LASTVISIT`
- **Finding source**: review/recheck-2026-12-02.md
- **Target**: `3640829453104176256`
- **Automated Check / Vetting Rule**: `oddstar.vet.lc_checks._without_disturbed_visits (systematics_window fails when the variation is gone without the disturbed visits)`
- **Linked Test**: `tests/test_neowise_disturbed_visits.py::test_variation_of_one_visit_with_a_disturbed_field_fails`
- **Additional Tests**: `tests/test_neowise_disturbed_visits.py::test_quiet_field_or_lasting_variation_passes`, `tests/test_neowise_disturbed_visits.py::test_too_few_steady_visits_is_not_evaluated`, `tests/test_neowise_disturbed_visits.py::test_vetting_rejects_the_star`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Halo batch 9 left Gaia DR3 3640829453104176256 at Tier C for a W2 trend (slope S/N 4.32, limit 4.0) over 22 NEOWISE visits. The trend is the last visit of the mission (2024.50), 0.23 mag below the median in W2. In that visit the ten comparison stars are at -1.39 +/- 0.77 mag in W2 and -0.47 mag in W1. Without the visit the slope S/N is 2.68 and the star is not flagged. systematics_window passed: the ensemble moved the other way from the star (r = -0.705) and its large error in that visit kept its reduced chi-square at 1.31.

## Generic Lesson
A comparison ensemble read as a whole (correlation with the target, chi-square of the ensemble) misses one bad visit when the comparison stars scatter widely in it: the scatter becomes a large error, and a large error hides the deviation. The ensemble is now also read visit by visit. A visit whose ensemble offset or error is at least 0.5 x the target's amplitude is disturbed, the channel's thresholds are applied to the target without the disturbed visits, and systematics_window fails when the target is then not flagged. A variation that stays passes; fewer than min_visits left is not_evaluated. On the 72 stars the seven stored live runs flagged, 15 have a disturbed visit (the last of the mission in every case), 14 of them failed the check already and one verdict changes.

## Automation & Regression Test
Enforced via `oddstar.vet.lc_checks._without_disturbed_visits (systematics_window fails when the variation is gone without the disturbed visits)` and verified in `tests/test_neowise_disturbed_visits.py::test_variation_of_one_visit_with_a_disturbed_field_fails`.
