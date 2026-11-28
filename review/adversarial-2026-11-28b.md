# Adversarial review of Gaia DR3 6780526790741016576 (halo batch 7)

| Gaia DR3 source | Recommended disposition | Evidence that determines the disposition |
| --- | --- | --- |
| 6780526790741016576 | **Explained as a sky-background artefact in the TESS photometry** | The flagged 6-hour dip of TESS sector 1 coincides with a rise of the sky background over the whole field. Its depth grows with the size of the photometric aperture, from 1.4 % to 5.9 %, and falls to 0.3 % when the background is fitted locally. Other stars on the same pixels dip or brighten at the same cadences. Two reviewers and a direct read of the archive light curve agree. |

Review status: 3 rounds, one model family, human checklist 3 of 13. All three reviewers were Claude models (two Opus, one Sonnet), so rule R10 is not met: no second model family took part.

## 6780526790741016576 / TIC 92352505 / UCAC4 278-227420

### What the pipeline reported
Run `v1170-halo-b7a-optical_dips` (config 1.17.0, hash `e18d917bd58d`) flagged one dip in the QLP light curve of TESS sector 1: depth 0.037 in a 6 h box centred at BTJD 1342.641 (12 August 2018), S/N 22.9, and no other dip above 0.030 in sectors 1, 27, 68 and 95. Fusion `v1170-halo-b7a-fusion` put the star at Tier C. Five vetting checks passed and `second_survey` was not evaluated:

- `pipeline_agreement` passed: measured without the running median, the box is 0.0326 ± 0.0091 deep in QLP and 0.0335 ± 0.0064 in the pipeline's own extraction from the TESScut pixels (1.6 px aperture, median of a 4 to 6 px annulus as background).
- `systematics_window` passed: at the event the background under the aperture is 1.01 times the star's flux above the sector median, but that is 3.47 standard deviations of the sector's background, below the limit of 5; the centroid moves by 11.3 standard deviations but 0.035 px, below the limit of 0.05 px.

One-star mode at the same config also gives Tier C.

### What the reviewers measured
- **The numbers are reproduced.** The QLP light curve of TIC 92352505 has a dip from BTJD 1342.465 to 1342.755: 14 cadences, all with quality flag 0. Rounds 2 and 3 get a mean depth of 3.4 % and 3.8 % for the best 6 h box. The S/N of 23 is reproduced by round 2 with a red-noise estimate (22.9); a white-noise estimate gives 38 to 39 (rounds 2 and 3). One cadence is 10 % down.
- **The depth grows with the aperture.** The three QLP apertures give 1.85 %, 3.4 % and 4.2 % (small, nominal, large). Round 2's own apertures of 3, 8, 17 and 28 pixels on the TESScut pixels give 1.6 ± 0.13 %, 2.6 ± 0.17 %, 4.2 ± 0.27 % and 5.9 ± 0.36 %. A dimming of the star has the same fractional depth in every aperture.
- **The background rises at the same cadences.** The background around the star rises by 56 to 57 e/s per pixel, from a level of 150 to 167, with the same 7 h profile as the dip (rounds 2 and 3). The target flux and that background correlate at r = −0.93. The QLP background column has spikes at BTJD 1342.558 and 1342.579.
- **With a local background fit the dip is gone.** Round 3's aperture photometry with a plane fitted to the local background gives 0.26 ± 0.09 % (0.10 to 0.60 % over 12 settings); the same procedure recovers an injected 3.7 % dip at 3.1 %. Round 2's fit of a curved background plus the star leaves 1.3 ± 0.1 %, and that remainder still follows the background.
- **The difference image shows no star.** In-dip minus out-of-dip is a smooth sheet of 53 to 61 e/s per pixel over the whole cutout, with no deficit shaped like a star (rounds 2 and 3).
- **Other stars show it too.** Three stars of similar brightness on the same cutout dip at the same cadences (TIC 92352504 by 5.8 %, 92365829 by 5.6 %, 92351005 by 2.8 %) and one brightens by 5.7 % (TIC 92351032); their light curves correlate with the target's at 0.77 to 0.90 (round 2).
- **Other light-curve products disagree.** For the same cadences: TGLC profile-fit 1.1 to 1.5 %, T16 1.3 to 2.3 %, TGLC aperture an 18 % brightening, eleanor-lite 5.9 %, TASOC raw 15 % (rounds 2 and 3).
- **The blind round saw nothing at this time.** Round 1 measured four unlabeled stars with its own aperture photometry. The three deepest sector 1 dips of every star are at BTJD 1348.0 to 1349.3, shared by all four, in the pointing-jitter interval of sector 1. It described the target as an ordinary metal-poor halo star without being told it was a candidate.
- **Ruled out by measurement.** A neighbour: the nearest Gaia source is G = 21.6 at 17.6″ and the brightest within 1′ has 4.8 % of the target's flux. A Solar System body: IMCCE SkyBoT finds nothing brighter than V = 19.5 within 15′ and the nearest body 180″ away. A momentum dump: the nearest is 7 to 10 h before the event.
- **The star itself is ordinary.** G = 13.81, parallax 1.052 ± 0.019 mas (about 950 pc), tangential velocity about 265 km/s, RUWE 0.89. GALAH DR3 gives Teff 5723 ± 110 K, log g 3.98, [Fe/H] −0.50 ± 0.11 and [α/Fe] +0.37: a metal-poor halo star near the turn-off. 2MASS and AllWISE are photospheric with clean flags. NEOWISE is flat (visit scatter 0.011 mag in W1 and 0.024 mag in W2 over 21 visits). SIMBAD lists it as a high proper-motion star with no variable class; VSX has no entry.

The coordinator read the QLP file of sector 1 directly from MAST (`hlsp_qlp_tess_ffi_s0001-0000000092352505_tess_v01_llc.fits`). Medians over the 14 cadences against the rest of the segment (BTJD 1339.8 to 1347.4): small aperture 1.44 %, nominal aperture 2.77 %, large aperture 3.38 %. The background column `SAP_BKG` is −294 in the dip against +136 outside and its error column is 2927 against 515. All 14 cadences have quality flag 0.

### Findings that concern the pipeline
Findings 1 to 3 are fixed in config 1.18.0 (`configs/CHANGELOG.md`, lessons `L010_*`, tests in `tests/test_search_dip_background.py`). Findings 4 and 6 stay open. Finding 5 is documented and its two findings stay open.

1. **The background test measured the excursion and did not act on it.** `systematics_window` found the background under the aperture higher by 1.01 times the star's flux, but only 3.47 standard deviations, because the background of sector 1 varies strongly over the whole sector. Both limits must be met, so the check passed. (Findings `R2-BKGAPSCALE`, `R3-BKGART`, `R2-QLPNOFLAG`.) Fixed in 1.18.0: the box the search flagged is measured against the rest of its own segment, where the rise is 0.89 times the star's flux and 10.3 standard deviations.
2. **No test of the depth against aperture size.** The QLP file carries a small and a large aperture beside the nominal one; the pipeline reads only the nominal one. (Findings `R2-BKGAPSCALE`, `R2-QLPNOFLAG`.) Fixed in 1.18.0: the pipeline's own extraction measures four concentric apertures of 3, 8, 19 and 39 pixels. For this box the depths are 0.019, 0.033, 0.052 and 0.072; the part that follows the star's light is 0.0050 ± 0.0015. The QLP apertures are still not read.
3. **The two extractions share the background error.** `pipeline_agreement` compares QLP with an aperture extraction that subtracts an annulus median. Both over-subtract when the sky brightens unevenly, so their agreement did not test the background. (Findings `R2-PIPEDISAGREE`, `R3-PRODDISAGREE`.) Fixed in 1.18.0: `pipeline_agreement` still passes for this box and its note says it does not test the background; `systematics_window` fails a box with a background rise whose missing flux follows the number of pixels.
4. **No comparison stars for a TESS dip.** The pipeline compares field stars for NEOWISE changes but not for TESS dips. Stars on the same cutout show the event. (Findings `R2-COMPSTARS`, `R3-COMPSTAR`.) Open: the vetting cutout of 13 × 13 pixels holds too few stars.
5. **The S/N definition is not stated.** 23 is a red-noise figure; a white-noise estimate gives 38 to 39. Neither says where the signal comes from. (Findings `R2-SNRDEF`, `R3-SNRDEF`.) The definition is now written in `docs/channels/optical_dips.md`; the findings stay open because no test is linked.
6. **The centroid moved by 11.3 standard deviations and was not flagged**, because the shift of 0.035 px is under the 0.05 px minimum. Found by the coordinator in the vetting evidence; not tested by the reviewers. Open: the limit is unchanged.

Not obtained: an ASAS-SN Sky Patrol light curve (no anonymous access), ATLAS forced photometry (needs an account), Gaia epoch photometry (ESA archive closed), TESS sector 105 with a local background, and the cause of the background rise in the sector 1 data release notes. CDS Strasbourg was down for all three rounds; SIMBAD and VizieR were read from the Harvard mirrors. (Findings `R3-UNTESTED`, `R3-COVERAGE`.) Round 1 also recorded four `info` findings on two comparison stars (a 3.35″ companion and an unconfirmed VSX eclipsing binary near 6779021009566951936; binary indicators and a missing sector for 6779037467882306048).

## Human checklist

- [x] For 6780526790741016576, check for a Solar System body at the event. Closed: IMCCE SkyBoT (observatory code C57) at BTJD 1342.50, 1342.64 and 1342.80, nearest body 180″ away at V 20.3 (round 3); round 2 finds the nearest at 348″.
- [x] For 6780526790741016576, check whether a neighbour carries the dip. Closed: the difference image is a smooth background offset with no star-shaped deficit, and the brightest Gaia source within 1′ has 4.8 % of the target's flux (rounds 2 and 3).
- [x] For 6780526790741016576, repeat the photometry with a different background treatment. Closed: 0.26 ± 0.09 % with a local plane background, and an injected 3.7 % dip is recovered at 3.1 % (round 3); the QLP apertures give 1.44 %, 2.77 % and 3.38 % (coordinator).
- [ ] For 6780526790741016576, open the ASAS-SN Sky Patrol light curve at RA 313.83120, Dec −34.40665 and look at 2018-08-12 03:20 UTC ± 6 h (HJD 2458342.64).
- [ ] For 6780526790741016576, obtain ATLAS forced photometry for the same epoch (needs an account).
- [ ] For 6780526790741016576, check Gaia epoch photometry near BTJD 1342.6 when the ESA archive reopens on 2 December 2026. The star has no variability flag, so it may not exist.
- [ ] For 6780526790741016576, make a light curve of TESS sector 105 with a local background (MAST holds only TICA images, no QLP file) and repeat sectors 27, 68 and 95 the same way, looking for any dip of 3 %.
- [ ] For 6780526790741016576, decide whether "single event" can be claimed: sector 1 has data holes at BTJD 1338.45 to 1339.79 and 1347.41 to 1349.54, and four sectors exclude a repeat only for periods under 26.6 d.
- [ ] For 6780526790741016576, confirm the cause of the background rise: read the sector 1 data release notes (scattered light, Earth and Moon angles for camera 1) for BTJD 1342.4 to 1342.9.
- [ ] For 6780526790741016576, fit the star's position per cadence with a PSF model over BTJD 1342.4 to 1342.9. Round 3's moment centroid was inconclusive at 0.1 px.
- [ ] For 6780526790741016576, look for ground-based radial velocities. Gaia gives an error of 7.06 km/s from 23 transits and no amplitude.
- [ ] For 6780526790741016576, repeat the 10″ cone in CDS SIMBAD, VizieR and the ASAS-SN variable-star catalogue when CDS is up again.
- [ ] For 6780526790741016576, look at the TESScut images of BTJD 1342.4 to 1342.9 by eye for the shape of the background rise across the star.

## Reproduction and review scope

Records: `review/records/REV-20261128-R1-*.json` (four positions: 6780526790741016576, 6779021009566951936, 6780474838816577536, 6779037467882306048), `REV-20261128-R2-6780526790741016576.json`, `REV-20261128-R3-6780526790741016576.json`. Each lists the queries it ran and a command that reproduces every finding.

Three reviewers were started in separate contexts with no access to the repository, the runs, the cache or the dossiers. Round 1 received four unlabeled positions: the candidate and three Gaia stars of similar brightness and colour within 0.21°, in mixed order, with no statement that any of them was a candidate. The standard packet builder was not used because it falls back to fixture positions for live IDs outside the fixture catalog. Rounds 2 and 3 received the identifier, the position and the numerical claim under test; round 3 also received six open questions. Each reviewer retrieved public observations itself. The ESA Gaia archive was closed, so Gaia DR3 was read from the ARI Heidelberg mirror.

The disposition above is a recommendation of the review. Fusion run `v1170-halo-b7a-fusion` (config 1.17.0) registered the star at Tier C. At config 1.18.0 (hash `a839843951d5`) the dip channel was run again on halo batches 5 to 7 (runs `v1180-halo-b5a-optical_dips`, `v1180-halo-b6a-optical_dips`, `v1180-halo-b7a-optical_dips`): the same 22, 24 and 29 stars are flagged, and the only vetting status that changes is `systematics_window` of this star, from pass to fail. One-star run `inspect-6780526790741016576-dr3-a839843951d5` registered the star as Rejected on that check, with its evidence under `registry/evidence/6780526790741016576/`. The review records and the findings still open are in the ledger.
