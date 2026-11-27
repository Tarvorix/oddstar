# Adversarial review of Gaia DR3 3885323971121898880 (halo batch 5)

| Gaia DR3 source | Recommended disposition | Evidence that determines the disposition |
| --- | --- | --- |
| 3885323971121898880 | **Explained as one Moon-affected exposure** | The flagged infrared change is a single NEOWISE exposure taken 5.8° from the Moon, with a W2 sky level 16 times the usual one. Three reviewers and a direct archive query agree on the exposure and its flags. Every other visit of the star is flat. |

Review status: 3 rounds, one model family, human checklist 4 of 9. All three reviewers were Claude models (two Opus, one Sonnet), so rule R10 is not met: no second model family took part.

## 3885323971121898880 / AllWISE J104319.35+144336.4

### What the pipeline reported
Run `v1130-halo-b5a-ir_timedomain` (config 1.13.0) flagged the star for a W2 jump of S/N 8.75: the visit of 2023.93 was 0.39 mag fainter in W2 than the other 20 visits of 2014 to 2024, with W1 unchanged. Fusion put it at Tier C with false-alarm probability 4.9e-7. The checks `systematics_window`, `neighbour_signal` and `second_survey` passed.

### What the reviewers measured
- **The visit is one exposure.** NEOWISE-R holds 258 exposures of the star in 21 visits. Twenty visits have 10 to 26 exposures each. The late-2023 visit is the single exposure 56796r/046 at MJD 60283.194 (2023-12-05). Round 1 found the same one-or-two-exposure visit for three other stars of the field, so it is a gap in coverage and not a property of the star.
- **The number is reproduced.** That exposure gives W2 = 12.675 ± 0.174 against a median of 12.306 for the other visits: +0.37 mag, 2.1 times its own error. W1 differs by −0.03 mag. The other 20 visit medians have a standard deviation of 0.017 mag and a full range of 0.069 mag.
- **The exposure is Moon-affected.** `moon_masked` is 11 (both bands), the Moon is 5.8° away, the W2 sky level is 801 against about 50 in the star's other exposures, and the W2 S/N is 6.2 against about 23. `cc_flags` is 0000 and `qual_frame` is 10, so neither flags it.
- **Other stars in the same exposure show the same effect.** Thirteen stars of similar W2 brightness in that exposure scatter by 0.53 mag (robust), and 31 per cent of them are off by at least 0.37 mag. The 52 stars measured in it show no W1 shift (median 0.003 mag). The brighter star 20.9″ away also fades in W2 only in this exposure (+0.11 mag) and is flat in its other 20 visits.
- **Moon-affected exposures of this star are unreliable in general.** Its 25 Moon-flagged exposures scatter by 0.34 mag in W2 against 0.06 mag for the clean ones.
- **Nothing else changed.** ZTF r is 13.577 three days after the exposure against a baseline of 13.567 (scatter 0.016). TESS sector 72 is flat to 0.2 per cent at that time. No known Solar System body lies within 26″ (IMCCE SkyBoT), and `sso_flg` is 0.
- **The star itself is ordinary.** A metal-poor F/G dwarf (Teff 6069 K, [M/H] −0.84, absolute G 4.40) at about 690 pc with a tangential velocity of about 164 km/s. Its colours from Gaia, 2MASS and AllWISE are those of a normal photosphere. The blind round described it as "nothing notable" without being told it was a candidate.

The coordinator repeated the key query at IRSA (`neowiser_p1bs_psd`, 2.9″ cone, MJD > 60000): 24 exposures, of which the one at MJD 60283.19380638 has `moon_masked` 11, `w2sky` 800.944, `w2snr` 6.2 and `w2mpro` 12.675; the ten exposures of May 2023 and the thirteen of May 2024 have `moon_masked` 00 and `w2sky` 47 to 53.

### Findings that concern the pipeline
Findings 1 to 3 are closed by config 1.15.0 and lessons `L009_*` (see the checklist). Finding 4 and the unconfirmed photometry stay open.

1. **A visit made of one exposure can carry a flag.** `ir_timedomain` compares visit fluxes and gives a one-exposure visit the same error floor as a visit of 10 to 26 exposures. The jump of S/N 8.75 is a 2.1-sigma point on its own catalogue error. (Findings `R2-SINGLEFRAME`, `R2-QUALCUTS`.)
2. **Moon-affected exposures are not removed.** The NEOWISE fetch keeps every exposure with `qual_frame > 0` and does not read `moon_masked`, `w2sky` or the per-band S/N. (Findings `R2-MOONSKY`, `R3-MOONFRAME`, `R3-FLAGGAP`.)
3. **The comparison-star check did not catch it.** `systematics_window` compares visit medians of field stars and found the ensemble steady (0.039 mag against 0.408 mag for the target). The effect is a scatter within one exposure, not a common shift, so a median over ten stars hides it. (Finding `R2-COMPSTARS`.)
4. **The quoted amplitude was slightly high.** 0.37 mag against the reported 0.39; the difference is inside the 0.17 mag error of the exposure. (Findings `R2-AMPLITUDE`, `R3-CLAIMNUM`.)

Not confirmed: the round-3 reviewer's own aperture photometry on the exposure gives a W2 offset of +0.81 ± 0.25 mag, twice the catalogue value, with a frame zero point 0.20 mag off. It supports a W2-only effect in that exposure and nothing more. (Finding `R3-OWNPHOT`.)

## Human checklist

- [x] For 3885323971121898880, check whether the brighter star 20.9″ away carries the change. Closed: it is resolved by WISE, flat in its other 20 visits, and fades in W2 only in the same exposure.
- [x] For 3885323971121898880, check for a Solar System body at the exposure time. Closed: IMCCE SkyBoT cone search at JD 2460283.6938, nearest body 26″ away at V 22.4; `sso_flg` 0.
- [x] For 3885323971121898880, check optical surveys near 2023.9. Closed for ZTF r and TESS sector 72: no change.
- [ ] For 3885323971121898880, look at the W2 image of exposure 56796r/046 and its mask and uncertainty planes (IRSA IBE, `neowiser/p1bm_frm/6r/56796r/046`) for the Moon gradient across the star.
- [ ] For 3885323971121898880, find out why the December 2023 visit has one exposure where the others have 10 to 26: were the rest rejected or never taken (`neowiser_p1bs_frm` near MJD 60280 to 60290)?
- [ ] For 3885323971121898880, read the unTimely or unWISE time-resolved coadd of December 2023 at the position. The IRSA unWISE image table stops before 2023.
- [ ] For 3885323971121898880, obtain the ASAS-SN Sky Patrol and ATLAS forced-photometry light curves for late 2023. Neither could be read without an account.
- [ ] For 3885323971121898880, confirm with AAVSO VSX and SIMBAD that no variable-star classification exists at the position. Round 3 got service errors; round 1 found no match through mirrors.
- [x] For 3885323971121898880, decide the exposure cuts and the minimum number of exposures per visit for `ir_timedomain`, measured on real NEOWISE exposures, and re-run the channel on halo batch 5. Closed: config 1.15.0 drops Moon-flagged exposures and visits of fewer than eight exposures (measured on 370,600 exposures, `configs/CHANGELOG.md`); in run `v1150-halo-b5a-ir_timedomain` the star's light curve is flat (reduced chi-square 0.46) and it is not flagged. Lessons L009 close findings 1 to 3 above.

## Reproduction and review scope

Records: `review/records/REV-20261127-R1-*.json` (four positions), `REV-20261127-R2-3885323971121898880.json`, `REV-20261127-R3-3885323971121898880.json`. Each lists the queries it ran and a command that reproduces every finding.

Three reviewers were started in separate contexts with no access to the repository, the runs, the cache or the dossiers. Round 1 received four unlabeled positions: the candidate and three Gaia stars of similar brightness within 0.25° (3885310433385005440, 3885330838774504832, 3885310394730187648), in mixed order, with no statement that any of them was a candidate. The standard packet builder was not used because it falls back to fixture positions for live IDs outside the fixture catalog. Rounds 2 and 3 received the identifier, the position and the numerical claim under test; round 3 also received the five open checks as questions. Each reviewer retrieved public observations itself. The ESA Gaia archive was closed, so Gaia DR3 was read from the ARI Heidelberg mirror.

The disposition above is a recommendation. The registry still holds the star as registered by fusion run `v1130-halo-b5a-fusion` (Tier C); the review records and their open findings are in the ledger.
