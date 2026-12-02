# L011_metallicity_explains_colour_only: A low metallicity explains a place off the colour-luminosity locus, not a dip

- **Finding ID**: `F-2313527259757898240-20261202-METALDIP`
- **Finding source**: review/recheck-2026-12-02.md
- **Target**: `2313527259757898240`
- **Automated Check / Vetting Rule**: `oddstar.fuse.engine.assign_tier (OPTICAL_COLOR_CHANNELS)`
- **Linked Test**: `tests/test_search_dip_flagged.py::test_low_metallicity_explains_only_a_colour_or_luminosity_flag`
- **Added to Impostors**: `False`
- **Commit (introduced the lesson files)**: `not recorded yet (filled by `oddstar lessons record-sha` after the commit that adds this lesson)`

## What Happened
One-star mode at config 1.18.0 flagged Gaia DR3 2313527259757898240 and 4603809877338824064 in optical_dips and generic_outlier and gave Tier Explained: "Explained by 'metallicity'" ([Fe/H] = -1.59 and -1.31). The dip had five open checks. Only the two infrared channels were kept out of the reach of that explanation (lesson L005).

## Generic Lesson
A check that explains one kind of signal must not explain a star flagged for another kind. A failed metallicity check now explains a star only when every channel that flagged it is generic_outlier or underluminous; with any other channel flagged the star keeps the tier its other checks give. In the 14 stored fusion runs metallicity explained 7 stars and none of them had another channel flagged, so no stored tier changes.

## Automation & Regression Test
Enforced via `oddstar.fuse.engine.assign_tier (OPTICAL_COLOR_CHANNELS)` and verified in `tests/test_search_dip_flagged.py::test_low_metallicity_explains_only_a_colour_or_luminosity_flag`.
