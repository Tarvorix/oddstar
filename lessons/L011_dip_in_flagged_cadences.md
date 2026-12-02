# L011_dip_in_flagged_cadences: A TESS dip measured in cadences the images flag is not a measurement of the star

- **Finding ID**: `F-2313527259757898240-20261202-FLAGGEDCAD`
- **Related findings (addressed, not closed)**: `F-4603809877338824064-20261202-FLAGGEDCAD`
- **Finding source**: review/recheck-2026-12-02.md
- **Target**: `2313527259757898240`
- **Automated Check / Vetting Rule**: `oddstar.vet.lc_checks.search_dip_flagged (systematics_window fails on verdict 'flagged')`
- **Linked Test**: `tests/test_search_dip_flagged.py::test_systematics_window_fails_the_dip_in_flagged_cadences`
- **Additional Tests**: `tests/test_search_dip_flagged.py::test_box_in_flagged_cadences`, `tests/test_search_dip_flagged.py::test_flags_not_known`, `tests/test_search_dip_flagged.py::test_vetting_rejects_the_star_instead_of_leaving_it_open`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
Halo batch 9 left Gaia DR3 2313527259757898240 and 4603809877338824064 at Tier C for boxes of depth 0.034 (24 h, sector 29, S/N 127) and 0.032 (6 h, sector 53, S/N 14.7). All 144 and all 36 image cadences of the boxes carry quality flag 2048 (stray light from Earth or Moon). The QLP light curve the search reads has its own flag, which kept 103 and 22 of them; the vetting photometry leaves flagged cadences out, so no vetted bin held either box and five checks were not_evaluated. In the QLP files the background swings between -44,000 and 258,000 counts in the first box and the flux follows the background in the second.

## Generic Lesson
Two products of the same images can carry different quality flags. The search reads one product with that product's flag; the vetting photometry applies the flags of the images. A dip measured where the two disagree fell outside every vetted bin and the checks could only say not_evaluated. Each sector of the vetting light curves now records the runs of flagged image cadences, and systematics_window fails when at least half of the box the search flagged lies in them (systematics_flagged_box_frac 0.5). A box in unflagged cadences is not touched; a sector without the record gives not_known and stays not_evaluated.

## Automation & Regression Test
Enforced via `oddstar.vet.lc_checks.search_dip_flagged (systematics_window fails on verdict 'flagged')` and verified in `tests/test_search_dip_flagged.py::test_systematics_window_fails_the_dip_in_flagged_cadences`.
