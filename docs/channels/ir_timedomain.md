# Channel: `ir_timedomain`

## Physical Signature
Year-scale mid-infrared brightening, fading, steps, or bursts (3.4–4.6 um) while optical photometry stays steady or dims years later (collision-debris cascade signature).

## Inputs
- NEOWISE-R single-exposure `W1` and `W2` photometry binned into ~180-day visits (2013–2024).
- Overlapping ZTF `g`/`r`, ASAS-SN, and TESS optical light curves.

## Algorithm
1. Group NEOWISE exposures into semi-annual visit medians with MAD uncertainties. The error of a visit is the scatter of its
   exposures (1.4826 x MAD) over the square root of their number, and not less than 2 per cent of the visit flux or 0.05 mJy
   (`oddstar.io.neowise_bulk`). The reduced chi-squares and the jump S/N below are on that scale: without the floor they are
   several times larger for a star of 12th magnitude (review of 2026-12-04, findings `R2-STATS` and `R3-NOCOMPAT`).
2. Compute reduced `chi2_w1`, `chi2_w2`, linear slope SNR, largest single-visit jump SNR, and `W1 - W2` color excursion.
3. Require optical curve quietness (`optical_chi2 <= optical_flat_max_chi2`) during the baseline or early pre-eclipse window.

## Thresholds in Config
Defined in `configs/default.yaml` under `channels.ir_timedomain`:
- `reduced_chi2_threshold: 5.0`, `slope_snr_threshold: 4.0`, `jump_snr_threshold: 4.5`
- `optical_flat_max_chi2: 2.5`, `min_visits: 6`
- `neowise_bulk_max_attempts: 3`, `neowise_bulk_retry_backoff_s: 2.0` (survey NEOWISE fetch, since 1.1.0)
- `neowise_bulk_workers: 4` (concurrent IRSA requests of the survey fetch under one shared rate limit, since 1.1.1)
- `neowise_exclude_moon_masked: true`, `neowise_min_frames_per_visit: 8` (exposure cut and visit size, since 1.15.0)

## Known Impostors
- Bright blended W1/W2 neighbours, Mira/LPV long-period variables, and scan-direction detector systematics.

## Benchmark Objects
- Variable disks in Moor et al. (2021), `TYC 4209-1322-1`, and `ASASSN-21qj`.

## Failure Modes
- Single-exposure NEOWISE queries are heavy. Survey runs use the NEOWISE-only bulk path `oddstar.io.neowise_bulk.enrich_sample_neowise`
  (one 3" `neowiser_p1bs_psd` cone per star with a reduced column set, IRSA TAP backup), not the full vetting enrichment;
  it is cached content-addressed (re-runs and resumed runs are free), rate-limited by `archives.neowise.rate_limit_rps`, and retried
  `neowise_bulk_max_attempts` times with exponential backoff `neowise_bulk_retry_backoff_s`. Visit binning is shared with vetting
  section 3c (`bin_neowise_visits`); the comparison-star cone stays vetting-only.
- Coverage is part of the result. Every star gets a search status (`neowise_search_status`): `searched`, `no_coverage` (no rows or no
  usable frames), `insufficient_visits` (< `min_visits`), `failed` (query failed after retries) or `not_fetched` (never queried, e.g.
  beyond `--neowise-max-stars`). Only `searched` stars can be flagged or enter the null-report denominator; the others are listed as
  explicit `not_searched_<reason>` sample cuts, so a failed fetch is never counted as a quiet star.

## Lessons Applied
- Enforce `neighbour_signal` and `systematics_window` checks against bright W1/W2 blends and scan-angle systematics.

## Light-curve vetting rules for IR variability (config 1.1.0)
Fixtures set explicit `w1_w2_neighbour_blend` / `scan_systematic` flags (present = evaluated). Live stars are vetted on data:

- **`systematics_window`** (NEOWISE part): enrichment fetches `neowiser_p1bs_psd` within `neowise_comparison_radius_arcsec`, links
  detections into stars (1.5" friends-of-friends), drops the target (`neowise_comparison_exclude_arcsec`), keeps up to
  `neowise_comparison_max_stars` stars within `neowise_comparison_mag_window` W1 mag covering >= half the target visits, and forms
  the per-visit ensemble median W1/W2 offset on the target's visit grid (`neowise.comparison`, `None` where fewer than
  `neowise_comparison_min_stars` stars). When the target W2 variation passes this channel's own thresholds, the check fails as a
  scan/zero-point systematic if the target correlates with the ensemble (r >= `systematics_ensemble_corr` with ensemble amplitude
  >= `systematics_ensemble_corr_min_amp_frac` x target) or the ensemble varies significantly (reduced chi2 >= `reduced_chi2_threshold`)
  by >= `systematics_ensemble_amp_frac` x the target amplitude. Fewer than `neowise_comparison_min_stars` stars or a failed query
  gives `not_evaluated` for this part. Since config 1.2.0 the cone is 600" (was 150", which held 0 or 1 usable stars for almost
  every target) and is filtered by the archive to the target's W1 +/- (`neowise_comparison_mag_window` + 0.25 mag). Since 1.2.0 a
  star whose NEOWISE light curve varies and whose NEOWISE part is `not_evaluated` cannot pass `systematics_window` on its TESS
  part: the check is `not_evaluated`. Since config 1.7.0 a star brighter than the NEOWISE saturation limits
  (`neowise_saturation_w1_mag` 8.0, `neowise_saturation_w2_mag` 7.0; Explanatory Supplement II.1.c.iv) in every band that carries
  its variation fails this check: saturated profile-fit fluxes carry a brightness- and temperature-dependent bias that the quoted
  errors do not hold. Before 1.7.0 such stars had no comparison stars and stayed `not_evaluated`. Since config 1.19.0 the
  ensemble is also read visit by visit. A visit is disturbed when the ensemble's W2 offset from its own median, or the
  uncertainty of that offset (the scatter of the comparison stars about their median in that visit), is at least
  `systematics_ensemble_visit_frac` (0.5) x the target's W2 amplitude: the frames of that visit do not fix the photometric scale
  to the precision of the signal. The channel's own thresholds are then applied to the target without the disturbed visits. Not
  flagged without them: the check fails ("disturbed frames, not the star"). Still flagged: the check passes and the note says the
  variation stays without them. Fewer than `min_visits` visits left: `not_evaluated`. The metrics hold `disturbed_visits`,
  `disturbed_limit_mag` and `variation_without_disturbed`. The two older tests read the ensemble as a whole and miss a single
  bad visit when the ensemble moves the other way from the target (no positive correlation) and its large error keeps its
  reduced chi-square low. The case that led to the rule: Gaia DR3 3640829453104176256 (halo batch 9), slope S/N 4.32 from the
  last visit of the mission (2024.50, W2 0.23 mag fainter) where the ten comparison stars are at -1.39 +/- 0.77 mag; without
  that visit the slope S/N is 2.68 and the star is not flagged. Since config 1.20.0 the visits are also split by the time
  of year. WISE looks 90 degrees from the Sun, sees a star twice a year, half a year apart, and scans it in opposite
  directions; light of a neighbour, a diffraction spike or a latent then falls differently in the profile fit and the flux
  alternates between two levels. The check fails ("scan direction, not the star") when the star varies by the channel's
  thresholds, the visits of the two halves differ by at least `systematics_scan_direction_sigma` (5.0) in W1 or W2 (difference
  of the means over the scatter within the halves, not below the quoted errors), and the star is not flagged once each half's
  median is removed from both bands. A half needs `systematics_scan_min_visits_per_direction` (4) visits. The halves are laid
  where the visits bunch in the year. The test does not read the comparison stars, so it runs without them, and its result is
  in the metrics as `scan_direction` (`offset_w1_mag`, `offset_w1_sigma`, `offset_w2_mag`, `offset_w2_sigma`,
  `variation_without_offset`, `follows_scan_direction`). A trend, a step, a fading and a change in one visit are in both
  halves alike and are left by the test. It cannot tell the scan from a star that varies with a period of one year or of a
  year divided by an odd number: such a star fails with this note. The case that led to the rule: Gaia DR4
  5764277364604024960 (DR4 halo batch 1, Tier B with seven checks passed), 15 per cent brighter in every November visit than
  in every April or May visit, in W1 and W2 alike; the ten comparison stars are steady, so the ensemble tests passed. The
  review (`review/adversarial-2026-12-04.md`) found the cause: the afterimage of HD 77353 (W1 = 2.15), which lies one frame
  step (41.6 arcmin) from the star along the scan and is exposed just before it in the November scans only. The pipeline
  does not look for such a star and does not read the persistence flags of the exposures.
- **`evolved`** (since config 1.7.0 also for this channel): M_G < `vetting.evolved_mg_bright_limit` with Teff <
  `vetting.evolved_teff_max_k` (8000 K) fails: a luminous giant varies in the infrared by tenths of a magnitude (long-period and
  semi-regular variables). No absolute magnitude, or a giant-bright star with a default temperature, is `not_evaluated`.
- **`neighbour_signal`** (NEOWISE part): per-visit RA*cos(Dec)/Dec residuals from the Gaia PM track (`neowise.pm_residual_*_arcsec`)
  are fitted with offset + scan-direction parity + linear trend + W2 fractional flux. (a) A stationary blend makes the residual lag
  the PM track: the along-track trend gives a stationary flux share, failing when >= `vetting.neighbour_blend_flux_frac` at
  >= `neighbour_blend_sigma` (tested when the track is >= `neighbour_min_track_arcsec`). (b) A variable stationary source makes the
  residual follow the W2 flux: fail when that dependence is >= `neighbour_blend_sigma`. The note also gives the pull a stationary
  source at the star's 2010.5 position carrying the variable flux would produce. For Gaia DR3 5628404318169472 (review evidence of
  2026-11-17) the median residual is 0.053", the stationary share 0.03 +/- 0.01 and the predicted pull 0.35" against a measured
  0.009 +/- 0.017": the variable flux moves with the star (pass).
- **`second_survey`** (IR context): per survey/band seasons with >= `second_survey_min_season_nights` nights carry a robust error of
  the median (from nightly medians) plus `second_survey_season_floor_mag` in quadrature. The max-min seasonal range is significant at
  >= `second_survey_change_sigma`. W2 is interpolated to the season epochs; with >= `second_survey_min_overlap_seasons` overlapping
  seasons a weighted fit gives dOpt/dW2 and Pearson r. A band is `dimming_with_ir_brightening` (negative slope) or
  `brightening_with_ir_brightening` (positive slope) when |r| >= `second_survey_min_abs_corr` and |slope| >=
  `second_survey_slope_sigma` sigma, `uncorrelated_variation` when significant otherwise, `none` when not significant. The IR event
  window is the span of visits deviating from the first-three-visit baseline by >= half the maximum deviation; the note states
  which part each survey covers (ZTF from 2018, ASAS-SN V to ~2019). `fail` when a band brightens with W2 at a slope >=
  `second_survey_comparable_frac` (optical change comparable to the IR one: photospheric/accretion variability or a blended
  variable, contradicting circumstellar dust); `not_evaluated` when no season overlaps the window; otherwise `pass` with the
  classification and numbers, never described as clean when a significant change was found.

## The checks know which channel flagged the star (config 1.14.0)
`systematics_window`, `neighbour_signal` and `second_survey` each have a TESS part and a NEOWISE part. A dip candidate
in the detrend edge zone of a TESS sector (see `optical_dips.md`) keeps the TESS part `not_evaluated`, and until config
1.14.0 it also turned a `pass` of the whole check into `not_evaluated`, whatever the star had been flagged for. That
guard exists for a claimed optical dip: the running median can erase a dip next to a data gap, so "no dip found"
must not pass. A star flagged by this channel only claims no optical dip.

`vet_target` now passes the light-curve channels that flagged the star (`signals`) to the checks. For a star flagged
by `ir_timedomain` and not by `optical_dips`:

- `systematics_window` and `neighbour_signal` keep the verdict of their NEOWISE part when that part passed. The note
  starts by saying the TESS candidate is reported only, the TESS part stays `not_evaluated` in the metrics with its
  candidates, and the metrics hold `signals` and `edge_zone_reported_only`.
- `second_survey` tests the infrared context only; the metrics list the dip context under `contexts_not_under_test`.
- Nothing else changes: a NEOWISE part that is `not_evaluated` carries no pass, a TESS part that fails still fails
  the check, and `pipeline_agreement` and `sso_crossing` (TESS only) stay `not_evaluated` while a candidate lies in
  the edge zone.

A star flagged by both channels, a star flagged by no light-curve channel, and a direct call of a check without
`signals` behave as before. One-star mode (`inspect --live`) scores every channel, so the dip channel has to leave
the star unflagged on its own TESS light curve for this to apply; since 1.14.0 one-star mode gives the dip channel
that light curve (`_attach_single_star_search_data`).

The case that led to the rule: halo batch 5 (config 1.13.0), Gaia DR3 3885323971121898880 and 3263448268991427712,
both flagged by this channel only. In the batch run the TESS archive did not answer, the three checks passed on their
NEOWISE parts and two checks were open. Re-run with TESS loaded, one edge-zone bin (sector 22, 0.10 d from the edge)
and fifteen (sector 31) left five checks open, although the detrend found no dip above the threshold in either star.

## Exposure cut and visit size (config 1.15.0)
A visit is the median of the single exposures of one pass of the satellite (about a week every half year; 14
exposures at the median). Until config 1.15.0 every exposure with `qual_frame > 0` was used and a visit could be one
exposure. Now, in the search and in vetting alike (`oddstar.io.neowise_bulk.bin_neowise_visits` with
`exposure_cut_settings(cfg)`):

- an exposure whose `moon_masked` flags W1 or W2 is dropped (`neowise_exclude_moon_masked`). Such exposures are off
  by more than 0.3 mag in W2 8.0 per cent of the time against 0.89 per cent for the rest;
- a visit left with fewer than `neowise_min_frames_per_visit` (8) exposures is dropped whole. Visits of 5 to 7
  exposures are off by more than 0.1 mag in W2 3.8 per cent of the time, visits of 8 to 9 0.86 per cent, visits of
  12 or more 0.2 per cent;
- the field stars of the `systematics_window` ensemble lose their Moon-flagged detections too;
- the search and vetting send the same request (one column set that holds `moon_masked`), so vetting reads the rows
  the search scored. A fetch whose rows lack the column is a failed fetch and the star is not searched or vetted on it;
- `neowise.frame_cuts` records what was dropped (exposures, visits with date and size).

The numbers are from the 370,600 exposures of halo batch 5 (`configs/CHANGELOG.md`, 1.15.0). The case that led to
the rule is Gaia DR3 3885323971121898880: a jump of S/N 8.75 that was one exposure 5.8 degrees from the Moon
(`review/adversarial-2026-11-27.md`, lesson L009).

Known and not handled: exposures inside the South Atlantic Anomaly are kept (measured, see the changelog), and a slow
fade of a few mmag per year common to the stars of a field is not removed before `slope_snr` is computed.

