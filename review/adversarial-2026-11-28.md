# Adversarial review of Gaia DR3 4120051454339127808 (bulge run of 2026-11-17)

| Gaia DR3 source | Recommended disposition | Evidence that determines the disposition |
| --- | --- | --- |
| 4120051454339127808 | **Explained as catalogue photometry blended with a neighbour** | A brighter, very red long-period variable lies 4.6″ away. The star's 2MASS H and Ks and its AllWISE W3 and W4 entries are flagged as confused, low in S/N or upper limits. Three reviewers and direct archive queries agree on the neighbour and the flags. With the two stars fitted together the colours are those of an ordinary reddened giant. |

Review status: 3 rounds, one model family, human checklist 5 of 10. All three reviewers were Claude models (two Opus, one Sonnet), so rule R10 is not met: no second model family took part.

## 4120051454339127808 / 2MASS 17384299-1916561 / AllWISE J173842.96-191655.7

### What the pipeline reported
Run `live-bulge-out` (config hash `ce6e224fd31d`, 2026-11-17) flagged the star in `generic_outlier` only, with J−Ks and Ks−W3 each about 7 standard deviations from the sample. That run's vetting had two checks, both passed, and fusion `live-bulge-fusion` put the star at Tier B with false-alarm probability 9.0e-7. The claim given to rounds 2 and 3 was the catalogue photometry behind the flag: J = 11.26, H = 9.47, Ks = 9.04, W1 = 10.15, W2 = 10.27, W3 = 10.62, W4 = 7.71, so J−Ks = 2.23, Ks−W1 = −1.11 and Ks−W3 = −1.58.

One-star mode at config 1.16.0 (run `inspect-4120051454339127808-dr3-4d39a9bb40dd`, registered) gives Tier Rejected: nine checks fail, among them `wise_quality`, `centroid_offset`, `neighbours`, `cirrus`, `single_frames`, `evolved` and `extinction`.

### What the reviewers measured
- **The numbers are reproduced.** Rounds 2 and 3 read the same catalogue rows and get J−Ks = 2.227, Ks−W1 = −1.111 and Ks−W3 = −1.579. The 2MASS entry is 0.15″ to 0.18″ from the Gaia position and the AllWISE entry 0.52″, so the entries are the same star.
- **A bright red neighbour sits 4.6″ away.** Gaia DR3 4120051454343943680 (G = 14.08, BP−RP = 4.35) is 2MASS 17384282-1916599 (J = 9.90, H = 8.72, Ks = 8.31) and AllWISE J173842.82-191659.8 (W1 = 8.17, W3 = 7.95). It is twice as bright as the target at H and Ks, 6 times at W1 and 12 times at W3. Gaia classes it as a long-period variable; VSX lists it as a semiregular or Mira variable with a period of 70.13 d.
- **The catalogues flag the target's photometry.** 2MASS: `ph_qual` AAC, `cc_flg` ccc (confused in all three bands), Ks error 0.199 mag, Ks detected in 3 of 6 frames. AllWISE: `ph_qual` BBBU, `cc_flags` dH00, `nb` 2. W3 has S/N 3.6 and is detected in 1 of 10 frames. W4 = 7.71 has S/N 1.0 and no error: it is an upper limit, not a detection. CatWISE2020 and DENIS list only the neighbour.
- **Fitted together, the two stars are ordinary.** Round 2 fitted both stars on the 2MASS Atlas images with positions fixed to Gaia. The target comes out at J = 11.27, H = 10.50, Ks = 10.27, about 1.0 and 1.2 mag fainter at H and Ks than its catalogue row; the neighbour's fitted values match its catalogue row. The corrected colours J−Ks = 1.00, Ks−W1 = 0.12 and Ks−W3 ≈ −0.13 lie inside the field distribution (medians 1.21, 0.24, 0.18). The zero points scatter by 0.24 to 0.27 mag at H and Ks because the calibration stars are crowded.
- **An independent prediction agrees.** Round 3 predicted J ≈ 11.1, H ≈ 10.6 and Ks ≈ 10.1 (each ± 0.4) from Gaia and Pan-STARRS photometry and the Gaia extinction. Observed J fits; catalogue H and Ks are about 1 mag too bright. AllWISE W1 and W2 fit the predicted photosphere.
- **The target itself is steady.** ZTF r scatters by 0.027 mag over 747 points (error 0.026), ZTF g by 0.036 mag. The 21 AllWISE epochs of 2010 scatter by 0.078 mag in W1 (error 0.083). NEOWISE has no separate detections of the target: the 21-visit series at this position belongs to the neighbour.
- **The star is a reddened giant.** Gaia gives Teff 5261 K, log g 2.3 and A_G = 1.96; the line-of-sight reddening is E(B−V) = 0.79 (Schlafly & Finkbeiner). The three comparison stars of the blind round are the same kind of star with J−Ks ≈ 1.0, Ks−W1 ≈ 0.2 to 0.3 and Ks−W3 ≈ 0.1. The blind round described the target as an ordinary giant with blended infrared entries, without being told it was a candidate.

The coordinator repeated the key queries. Gaia DR3 (ARI mirror, 7″ cone): the neighbour is 4.64″ away with `phot_variable_flag` VARIABLE. 2MASS (`fp_psc`): the target row has `ph_qual` AAC, `cc_flg` ccc and Ks error 0.199; the neighbour row has Ks = 8.309. SIMBAD (Harvard mirror, 14″ cone): the only entry is `2MASS J17384282-1916599`, type LP*, 4.58″ from the target.

### Findings that concern the pipeline
All stay open; none is fixed in this change.

1. **Colours were built from rows their own flags mark as unreliable.** `generic_outlier` used the 2MASS Ks magnitude of a row with `cc_flg` c and quality C, and the AllWISE W4 upper limit as if it were a magnitude. (Findings `R2-CCFLAGGATE`, `R2-W4UPLIM`, `R3-W4UL`, `R3-KSQUAL`, `R2-W3DEBLEND`, `R3-W3BLEND`.)
2. **No test for an infrared-bright neighbour inside the 2MASS and WISE beams when the colours are formed.** The `neighbours` check of today's vetting does fail for this star, on W3 and W4. (Findings `R1-LPVBLEND`, `R2-BLEND2MASS`, `R2-NEIGHBORCHK`, `R3-NBR`.)
3. **The SIMBAD type was attached to the wrong star.** `known_variable` reports "SIMBAD type=LP*" for the target, and `docs/candidates.md` called the target a long-period variable. The SIMBAD entry is the neighbour's, 4.58″ away. Found by the coordinator while repeating the queries; round 1 reached the same identification.
4. **The TESS modulation cannot be assigned to the target.** `known_variable` reports a 10.47 d modulation; a TESS pixel is 21″ and holds both stars. Not tested by the reviewers.
5. **"About 7 sigma" depends on the sample.** Round 2 gets 3.6 to 8.3 standard deviations depending on the comparison sample and on which colour is used. (Finding `R2-SIGMADEF`.)

Not obtained: VVV and GLIMPSE do not cover the position (b = +6.4°); CDS Strasbourg was down for all three rounds, so VizieR and SIMBAD were read from mirrors where at all; ASAS-SN Sky Patrol, OGLE and unWISE were not read. (Finding `R3-CDSDOWN`.)

## Human checklist

- [x] For 4120051454339127808, check that the 2MASS, AllWISE and Gaia entries are the same star. Closed: offsets 0.15″ to 0.18″ (2MASS) and 0.52″ (AllWISE) from the Gaia position, rounds 2 and 3.
- [x] For 4120051454339127808, check whether W4 is a detection. Closed: `ph_qual` U, S/N 1.0, no error; it is an upper limit.
- [x] For 4120051454339127808, check whether the star varies. Closed for ZTF g and r (2018 to 2025) and the AllWISE epochs of 2010: scatter equals the errors.
- [x] For 4120051454339127808, find out which star the SIMBAD and VSX variable entries belong to. Closed: SIMBAD LP* is `2MASS J17384282-1916599`, 4.58″ away (Harvard mirror); VSX lists the same star with P = 70.13 d (round 1).
- [x] For 4120051454339127808, read the 2MASS quality and confusion flags of the target and the neighbour. Closed: target `ph_qual` AAC, `cc_flg` ccc; repeated by the coordinator at IRSA.
- [ ] For 4120051454339127808, measure the target and the neighbour separately at about 1″ resolution in J, H and Ks (VVVX or VHS through the VISTA Science Archive; DENIS lists only the neighbour). This settles the size of the 2MASS blend error.
- [ ] For 4120051454339127808, look at the 2MASS Atlas J, H and Ks images of the pair and at the residuals of a two-star fit (IRSA IBE). Round 2's fit has a zero-point scatter of 0.24 to 0.27 mag.
- [ ] For 4120051454339127808, look at the AllWISE W3 and W4 images for any emission at the target position apart from the neighbour's wings, and fit both stars on the W1 and W2 coadds (IRSA IBE, unWISE).
- [ ] For 4120051454339127808, obtain the ASAS-SN Sky Patrol and OGLE light curves at the position. Neither was read.
- [ ] For 4120051454339127808, redo the reddening with a three-dimensional dust map at the star's distance and a giant template fit, in place of round 3's rough colour relations.

## Reproduction and review scope

Records: `review/records/REV-20261128-R1-*.json` (four positions), `REV-20261128-R2-4120051454339127808.json`, `REV-20261128-R3-4120051454339127808.json`. Each lists the queries it ran and a command that reproduces every finding.

Three reviewers were started in separate contexts with no access to the repository, the runs, the cache or the dossiers. Round 1 received four unlabeled positions: the candidate and three Gaia stars of similar brightness and colour within 0.15° (4120049328420522752, 4120041494399158272, 4120052936193214336), in mixed order, with no statement that any of them was a candidate. The standard packet builder was not used because it falls back to fixture positions for live IDs outside the fixture catalog. Rounds 2 and 3 received the identifier, the position and the numerical claim under test; round 3 also received five open questions. Each reviewer retrieved public observations itself. The ESA Gaia archive was closed, so Gaia DR3 was read from the ARI Heidelberg mirror.

The registry holds the star as Tier Rejected from the one-star run named above; the review records and their open findings are in the ledger.
