# Adversarial review of Gaia DR4 5764277364604024960 (DR4 halo batch 1)

| Gaia source | Recommended disposition | Evidence that determines the disposition |
| --- | --- | --- |
| 5764277364604024960 (the same number in DR3 and DR4) | **Explained as an afterimage of a bright star in the NEOWISE exposures** | The star's W1 and W2 fluxes take two values: every November visit is 0.13 to 0.14 mag brighter in W1 and 0.15 to 0.18 mag in W2 than every April or May visit, for ten years, and within either half of the year the star is constant. WISE scans the star in opposite directions in the two halves. HD 77353 (W1 = 2.15, saturated) lies 41.6 arcmin from the star along the scan, one frame step, and is in the frame taken just before the star's frame in 127 of 142 November exposures and in none of 147 spring exposures. |

Review status: 3 rounds, one model family, human checklist 5 of 13. All three reviewers were Claude models (two Opus, one Sonnet), so rule R10 is not met: no second model family took part.

## 5764277364604024960 / LP 606-59 / TIC 863289 / AllWISE J090108.37-010839.8

### What the pipeline reported
Run `v1190-halo-dr4-b1a-ir_timedomain` (config 1.19.0, hash `e1222e02852f`, Gaia DR4) flagged the star for infrared variation over 21 NEOWISE visits from May 2014 to April 2024: reduced chi-square 15.71 in W1 and 14.36 in W2 (limit 5.0), largest jump between consecutive visits S/N 6.19 (limit 4.5), slope S/N 1.63. Fusion `v1190-halo-dr4-b1a-fusion` put it at Tier B with a combined false-alarm probability of 8.7e-11 and no open hole. All seven vetting checks passed:

- `systematics_window`: ten comparison stars within 600 arcsec vary by 0.048 mag in W2 against the target's 0.204 mag and do not follow it (r = 0.005); no visit is disturbed.
- `neighbour_signal`: the measured NEOWISE positions follow the star's proper motion of 0.19 arcsec a year (median residual 0.09 arcsec); the brightest Gaia source within 42 arcsec is G = 15.5 at 21.9 arcsec.
- `second_survey`: ZTF g and r season means from 2018 to 2025 range over 0.011 and 0.007 mag.
- `pipeline_agreement`, `sso_crossing`, `known_variable`, `evolved`: no TESS dip above 3 per cent in four sectors, no catalogued variability, a dwarf (M_G = 6.2, 5271 K).

### What the reviewers measured
- **The variation is in the archive rows.** All three rounds read the NEOWISE single-exposure table: 289 rows within 0.2 arcsec of the star's predicted track, 21 visits. The W1 and W2 visit means span 0.17 and 0.20 mag (round 2), 0.17 and 0.29 mag (round 3).
- **It is two levels, not a change in time.** Every November visit is brighter than every April or May visit: by 0.131 ± 0.005 mag in W1 and 0.159 ± 0.008 mag in W2 (round 1), 0.137 ± 0.010 and 0.152 ± 0.015 (round 2), 0.13 and 0.18 (round 3). Within a half of the year the visits agree: reduced chi-square 1.8 and 1.1 in spring, 2.3 and 1.8 in autumn (W1, W2; round 2).
- **The blind round found it unprompted.** Round 1 measured four unlabeled stars. It reported the two levels for this star only, called them instrumental in appearance and left them unresolved because it could not name the source of the extra flux. The three other stars show no difference between the halves of the year. All four fade slowly by about 0.002 mag a year in W1 and 0.004 in W2, which round 1 reads as an effect of the survey.
- **The two levels follow the scan.** The image rotation of the exposures is 17° in the November visits and 197° in the spring visits (round 3).
- **The November exposures are disturbed at the star.** The W1 profile-fit chi-square is 5.1 to 5.4 in November against 1.1 in spring (all rounds); the W1 sky is 21.8 against 16.4 DN (round 3); 63 of 142 November rows carry a persistence flag and no spring row does (rounds 1 and 2). November rows without the flag are as bright as those with it, 11.982 against 11.977 mag (round 2).
- **Own photometry on the images agrees.** Round 3 measured 570 single-exposure cutouts with an 8 arcsec aperture against three comparison stars: 0.14 mag in W1 and 0.27 mag in W2 between the two orientations. Its stack of November minus spring images shows diffuse extra flux south of the star.
- **The cause: HD 77353.** Round 2 found the K0 giant HD 77353 (AllWISE W1 = 2.15, saturated) 41.6 arcmin from the star in ecliptic latitude and 0.1 arcmin in longitude, one WISE frame step along the scan. It is detected in the frame taken just before the star's frame in the same scan for 127 of 142 November rows and for 0 of 147 spring rows; in spring the scan runs the other way and the bright star comes after. Its afterimage on the detector therefore lies on the star in November only. Round 3 saw the same disturbance without naming a cause.
- **Field stars do not show it.** 24 stars of W1 11.4 to 12.9 within 10 arcmin differ by at most 0.019 mag between the halves of the year (round 2); 17 stars within 2 to 9 arcmin by under 0.02 mag (round 3).
- **The optical is flat.** ZTF season medians span 0.016 mag in g (326 epochs) and 0.009 mag in r (412 epochs) (round 2); round 1's own TESS photometry of five sectors shows no dip of 3 per cent and no period.
- **Ruled out by measurement.** A blended neighbour: the nearest AllWISE source is 20.7 arcsec away, the profile fit has one component in all but two rows, and the position differs by under 0.06 arcsec between the halves of the year (round 2). A passing Solar System body: the offset returns every November for ten years.
- **The star itself is ordinary.** A K dwarf of the halo: parallax 2.978 mas (336 pc), proper motion 192 mas a year, tangential velocity about 306 km/s, radial velocity +264 km/s, no excess in W1 and W2 (K − W2 = 0.12).

The coordinator read the pipeline's stored visit fluxes and the AllWISE catalogue. The eleven spring visits average 4.381 mJy in W1 and 2.363 mJy in W2, the ten November visits 5.010 and 2.711 mJy; every visit of one half is below every visit of the other, and the scatter within a half (0.029 and 0.057 mJy in W1, 0.037 and 0.050 in W2) is no larger than the quoted errors (0.089 and 0.050). AllWISE J090157.96-002856.6 (W1 = 2.151, W2 = 1.857, quality `UUAA`) lies 41.6 arcmin from the star at position angle 17.3°, the direction of the scan that round 3 measured.

### Findings that concern the pipeline
Finding 1 is fixed in config 1.20.0 (`configs/CHANGELOG.md`, lesson `L012_variation_follows_scan_direction`, tests in `tests/test_neowise_scan_direction.py`). Findings 2 to 5 stay open.

1. **No test of the two halves of the year.** The star changed between two fixed levels in step with the scan direction and nothing compared them. (Findings `R1-NEOSEASON`, `R2-SEASONSPLIT`, `R3-SCANPARITY`.) Fixed in 1.20.0: `systematics_window` fails when the visits of the two halves differ by 5 sigma in W1 or W2 and the star is not flagged once each half's median is removed. For this star the halves differ by 15.2 sigma in both bands and the reduced chi-square falls from 15.71 and 14.36 to 0.20 and 0.64.
2. **The cause is not looked for.** The pipeline does not search for a saturated star one frame step (about 42 arcmin) along the scan, and does not read the persistence flags of the exposures. (Findings `R2-LATENT`, `R3-LOCALEXCESS`.) Open: the rule of 1.20.0 catches the two levels, not what makes them. Round 2 also shows that the flag alone would not do: unflagged November rows are as bright as flagged ones (finding `R2-FLAGCUT`).
3. **Comparison stars cannot see an artifact at one place on the detector.** The ensemble tests passed, correctly: the field is steady. (Finding `R2-COMPS`.) Open as a limit of the ensemble tests; the rule of 1.20.0 does not use the ensemble.
4. **The reviewers do not get the pipeline's chi-square and jump S/N.** They get a reduced chi-square of 48 to 141 in W1 and 16 to 99 in W2 and a largest jump of 9 to 21 sigma, against 15.7, 14.4 and 6.2. The pipeline's visit errors are not taken below 2 per cent of the flux or 0.05 mJy, which the reviewers' errors are. (Findings `R2-STATS`, `R3-NOCOMPAT`.) The floor is now written in `docs/channels/ir_timedomain.md`; the findings stay open because no test is linked.
5. **All four stars of the blind round fade slowly in NEOWISE**, by 0.002 mag a year in W1 and 0.004 in W2. Seen by round 1 only; no finding was filed. Open: the search's slope test does not subtract a field trend.

Not obtained: the single-exposure images side by side to see the afterimage itself, IMCCE SkyBoT (HTTP 403 for round 3), unWISE coadds per visit, ASAS-SN Sky Patrol (HTTP 500), ATLAS, Gaia epoch photometry, the WISE exposures of 2010, deep optical and infrared imaging. CDS SIMBAD and VizieR failed for all three rounds; SIMBAD was read from the Harvard mirror. (Findings `R3-OPENQS`, `R1-HALOKIN`, `R3-NATURE`: information, open.)

## Human checklist

- [x] For 5764277364604024960, check whether a neighbour carries the variation. Closed: the nearest AllWISE source is 20.7″ away, the profile fit has one component, and the position differs by under 0.06″ between the halves of the year (round 2); the centroids follow the proper motion with the same offset in both orientations (round 3).
- [x] For 5764277364604024960, look for a bright source in the frames taken before the star's frame in the same scan. Closed: HD 77353 (W1 = 2.15) is in the preceding frame for 127 of 142 November rows and 0 of 147 spring rows (round 2); AllWISE puts it 41.6′ away at position angle 17.3° (coordinator).
- [x] For 5764277364604024960, run the same test on other stars of the field. Closed: 24 stars within 10′ differ by at most 0.019 mag between the halves of the year (round 2), 17 stars by under 0.02 mag (round 3), and the three control stars of round 1 show no difference.
- [x] For 5764277364604024960, check the optical light curves at the NEOWISE visit dates. Closed: ZTF g and r season medians span 0.016 and 0.009 mag (round 2), with no pattern at the visit dates (round 3).
- [x] For 5764277364604024960, check TESS for dips and periods. Closed: five sectors (8, 34, 61, 88, 99) measured from the images, flat, no dip of 3 % and no period (round 1).
- [ ] For 5764277364604024960, look at the single-exposure images of one November visit (scan 54432a, MJD 56974.1) and one spring visit (MJD 57144) side by side in W1 and W2 and find the afterimage of HD 77353 at the star.
- [ ] For 5764277364604024960, run an IMCCE SkyBoT cone of 1′ at RA 135.2848, Dec −1.1447 for MJD 56974, 57338, 57702, 58067, 58433, 58797, 59164, 59528, 59893 and 60260 (observatory code C51), and read the IRSA table `neowisesbpropv2`.
- [ ] For 5764277364604024960, get coadds per visit (unTimely) for all 21 visits and compare their fluxes with the single-exposure visit means.
- [ ] For 5764277364604024960, look at deep imaging (Legacy Survey DR10, Pan-STARRS, SDSS) within 30″ of the star, in particular south of it and at the G = 20.8 source 10.8″ away.
- [ ] For 5764277364604024960, obtain ASAS-SN Sky Patrol and ATLAS forced photometry for 2014 to 2024 and Gaia DR4 epoch photometry, split at the NEOWISE visit dates.
- [ ] For 5764277364604024960, read the WISE single exposures of 2010 (`allsky_4band_p1bs_psd`, 3-band, 2-band): do the two scan directions differ there too?
- [ ] For 5764277364604024960, look at the AllWISE W3 and W4 images at the star: K − W3 is about 0.33 with W3 at S/N 4.5.
- [ ] For 5764277364604024960, repeat the 1′ cone in CDS SIMBAD and the AAVSO VSX when CDS is up again.
