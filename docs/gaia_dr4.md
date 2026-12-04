# Gaia DR4

Gaia DR4 opened on 2026-12-02. The pipeline can read it with `--release dr4`, also on a day when no Gaia query
service answers. The default release in `configs/default.yaml` is still `dr3`: two halo batches have been searched
on DR4, on validation certificates that are not from the DR4 catalogue (see "What is not done").

Code: `src/oddstar/io/gaia_dr4.py`, `src/oddstar/io/gaia_dr4_region.py`. Tests: `tests/test_gaia_dr4.py`,
`tests/test_gaia_dr4_region.py`. Under `--release dr3` the pipeline does not enter that module, and every DR3 query
text is what it was, so a stored DR3 answer is still found in the raw cache.

## What differs from DR3

The figures below were read from the real catalogue on 2026-12-02 and 2026-12-03: the table list of the ESA archive
and the files of one sky region (744,764 sources around Gaia DR3 2313527259757898240).

| | DR3 | DR4 | What the pipeline does |
| --- | --- | --- | --- |
| Epoch of positions | 2016.0 | 2017.5 | Every position the pipeline holds stays at 2016.0. A DR4 row is moved back 1.5 years with its own proper motion when it is read; the catalogue position is kept beside it (`ra_deg_dr4`, `dec_deg_dr4`). A cone search in the DR4 tables is laid at the star's 2017.5 place, 2 arcsec wider than asked, and the rows are cut at the radius asked after the move. |
| Temperature, gravity, metallicity, reddening | `teff_gspphot`, `logg_gspphot`, `mh_gspphot`, `ebpminrp_gspphot` | `teff`, `logg`, `mh`, `ebpminrp`, with `ap_origin` and `extinction_origin` naming their source | Read under the old names. The star records the origin (`teff_k_source: gaia_dr4_ap_xp`). |
| Binary flag and radial-velocity scatter | columns of `gaia_source` | `non_single_star` in `all_source_flags`; `rv_amplitude_robust`, `rv_chisq_pvalue` in `all_source_rvs` | Read from those tables. See "Radial-velocity scatter". |
| AllWISE and 2MASS cross-match | `allwise_best_neighbour`, `tmass_psc_xsc_best_neighbour` | none yet | The star's DR3 number is read from `dr3_neighbourhood` and the DR3 cross-match tables are asked with it. |
| Star numbers | | 97.0% of the stars that have a DR3 match keep their number, 3.0% get a new one | `source_id` is the DR4 number, `gaia_dr3_source_id` the DR3 number. SIMBAD is asked with the DR3 number. |

The move to 2016.0 was checked on a real star: the DR4 position of 2313527259757898240 lies 222 mas from its DR3
position as catalogued and 0.03 mas from it after the move.

**The link to DR3.** `dr3_neighbourhood` lists the DR3 sources near each DR4 source and marks one of them
`probable_match`. In the region read, 97.6% of the DR4 sources have exactly one probable match and the rest have
none; no DR3 number is claimed twice. A DR4 source without a probable match has no AllWISE or 2MASS row and is not
in a sample, as a DR3 star without a cross-match is not.

**Radial-velocity scatter.** DR3 listed an amplitude only for bright stars. DR4 lists one for faint stars too
(those measured with method 2), and for them it is noise: all 33,721 such stars of the region read have an
amplitude above the 5 km/s limit of the binary check, with a median of 196 km/s. The pipeline passes the amplitude
on only for method 1, as DR3 did. A method 2 star gets its scatter from the error of its mean velocity, as under
DR3; when that is above the limit the binary check is `not_evaluated`, not `fail`. The DR4 value is kept in the
record as `rv_amplitude_robust_dr4_kms`.

## Where the data come from

A read by star number or by position asks a Gaia TAP service first (ESA, then the mirrors at Heidelberg and
Potsdam). When none answers, the same rows are read from the Parquet files on ESA's download server
(`https://cdn.gea.esac.esa.int/Gaia/gdr4/`). The manifest says which route gave the rows (`dr4_source` or
`dr4_bulk_gaia_source`, and so on).

The files are split by sky region and sorted by star number. The pipeline reads the end of a file (two requests)
and then only the columns it needs of the block that can hold the star: about 50 MB and two seconds for one star.
After a round in which no service answered, the services are not asked again for 15 minutes; a stored answer is
still used. Reading the files needs `pyarrow` (`pip install 'oddstar[gaia_bulk]'`; it is in the lock file).

## A whole region without a service

A live sample starts from the list of every star of a region and needs each star's row, its DR3 number and its rows
in Gaia DR3's AllWISE and 2MASS best-neighbour tables. When no TAP service answers at all, the region is read once
from the release files and stored (`src/oddstar/io/gaia_dr4_region.py`, tests in `tests/test_gaia_dr4_region.py`):

1. **The stars.** Every `GaiaSource` file of a sky patch that can hold a star of the region is read, and the
   region's cut is applied to the rows. The cut is the one of the index query; a test evaluates both on the same
   rows, at each limit and with missing values.
2. **The DR3 number** of each star, from `Dr3Neighbourhood`.
3. **The cross-match rows** of those DR3 numbers, from the files of `gaiadr3.allwise_best_neighbour` and
   `gaiadr3.tmass_psc_xsc_best_neighbour` (`Gaia/gedr3/cross_match/`; the DR3 cross-match is the EDR3 one). These
   files are sorted by the other catalogue's number, so each is read through once and only the region's rows are
   kept. The MD5 of every file is checked against the server's list.

The match to AllWISE and 2MASS is Gaia's own, with the same cuts on `number_of_neighbours` and `number_of_mates` as
under DR3. Nothing is matched by position.

**The halo region, read on 2026-12-03** (19 minutes, six files at a time): 628 `GaiaSource` files, the link
table of 393 sky patches, 33 AllWISE and 47 2MASS cross-match files.

| | Stars |
| --- | --- |
| Pass the halo cut in DR4 | 10,941 |
| Have a probable DR3 match | 10,917 (10,825 keep their number) |
| Have a row in Gaia DR3's AllWISE best-neighbour table | 10,580 |
| Have a row in Gaia DR3's 2MASS best-neighbour table | 10,873 |
| Have both rows and pass the cross-match cuts | 10,492 |
| Of those, not in the sample of any DR3 run | 9,071 |

*Check against the services.* Earlier DR3 runs asked the TAP services for the best-neighbour rows of 7,923 DR3
numbers, and the answers are in the raw cache. 2,329 of those numbers are in the DR4 halo catalogue. The rows read
from the files are the rows the services gave: 2,260 of 2,260 AllWISE rows and 2,321 of 2,321 2MASS rows are equal
(name, `number_of_neighbours`, `number_of_mates`), and the 69 and 8 numbers without a row have none in either.

*The DR4 halo list is not the DR3 halo list.* The DR3 list has 28,274 stars and the DR4 list 10,941; 8,139 are in
both. The cut is the same; the metallicities are not. Of 448 DR3 halo stars looked up in five DR4 files, 132 pass
the cut in DR4 and 280 fail it on metallicity alone: their DR4 [M/H] has a median of -0.63, above the limit of
-0.8 that their DR3 value was below. 2,802 stars are in the DR4 list only.

The stored catalogue (`dr4_bulk_region_<region>` in the raw cache) is a stored copy of the release: the sample
fetch, `gaia_dr4.source_rows`, `gaia_dr4.dr3_ids` and `mirror_sample.dr3_best_neighbours` read it before they ask
a service. Each file read is also stored as a piece, so an interrupted read goes on where it stopped. A star that
is in no stored catalogue is asked for as before.

A sample search starts the read by itself when the index query fails and no mirror answers, and reports its
progress on standard error.

## Running it

```
oddstar inspect "Gaia DR3 2416540641603369984" --live --release dr4
oddstar search optical_dips --live --region halo --release dr4 --skip-searched
```

- One-star mode takes a DR4 number, or a DR3 number written as `Gaia DR3 <number>`, which it translates.
- `--skip-searched` leaves out of a live DR4 sample every star whose DR3 number is in the committed sample of a DR3
  run (`registry/samples/`), so a DR4 batch holds only stars no batch has searched. It does nothing under DR3.
- `--after-random-index` works as before, but DR4's `random_index` is a new shuffle. A cursor from a DR3 batch does
  not mean the same thing under DR4. Start a DR4 series at the beginning and use `--skip-searched`.

## What is not done

- **Two batches have been searched on DR4**, and they ran on certificates from a stand-in (see below). Halo batch 1
  (`v1190-halo-dr4-b1a-*`, 2026-12-03, config 1.19.0): the first 1,000 stars of the stored halo list, by DR4
  `random_index`, whose DR3 number is in no DR3 sample (15 of them have a new number in DR4). 183 flagged targets:
  1 Tier B, 63 Tier C, 6 Explained, 113 Rejected. All 63 Tier C are plate sources of the `vanishing` channel.
- **The Tier B of that batch is Rejected.** 5764277364604024960 (LP 606-59, `ir_timedomain`) passed all seven
  checks. Its 21 NEOWISE visits alternate: the eleven spring visits average 2.36 mJy in W2 and the ten November
  visits 2.71 mJy, 15% more, and W1 does the same (4.38 and 5.01 mJy). Within each half the scatter is no larger
  than the measurement error. Three review rounds (`review/adversarial-2026-12-04.md`) found the cause: the
  afterimage of HD 77353 (W1 = 2.15), which lies one frame step from the star along the scan and is exposed just
  before it in the November scans only. Config 1.20.0 adds a test for a variation that follows the scan direction
  (`configs/CHANGELOG.md`), and a one-star run on DR4 at that config registers the star as Rejected.
- **Halo batch 2** (`v1200-halo-dr4-b2a-*`, 2026-12-04, config 1.20.0): the next 1,000 stars of the stored halo
  list, after DR4 `random_index` 339473692, whose DR3 number is in no DR3 sample (6 of them have a new number in
  DR4); none is in batch 1. The last star has `random_index` 677720264, where a third batch starts. Flagged per
  channel: `underluminous` 0 of 1,000, `ir_excess` 1 of 1,000, `ir_timedomain` 23 of 997, `vanishing` 148 of 3,008
  plate sources, `generic_outlier` 7 of 1,000, `spectral_lines` 0 of 94, `optical_dips` 22 of 724;
  `radio_narrowband` searched no star (994 without a recording, 6 not downloaded). 199 flagged targets: 1 Tier B,
  67 Tier C, 17 Explained, 114 Rejected. All 67 Tier C are plate sources of the `vanishing` channel.
- **The Tier B of batch 2 is not reviewed, and the archive rows point to a blend.** 3759491324954330112
  (AllWISE J105733.53-100141.2, `ir_timedomain`) passed all seven checks: over 20 NEOWISE visits it fades from
  6.56 to 5.65 mJy in W1 and from 3.42 to 2.98 mJy in W2 (slope S/N 9.3), and ZTF g and r are flat. The
  coordinator read the AllWISE and NEOWISE catalogue rows. AllWISE fits two sources there: the star (W1 = 12.21)
  and Gaia DR4 3759491320659081472 (W1 = 12.42, G = 16.1), 5.5 arcsec east of it. The NEOWISE single exposures
  fit one source (W1 = 11.70 falling to 11.85) that lies between the two, 2.2 arcsec east and 0.8 arcsec south of
  the star, with a profile-fit chi-square of 33 rising to 55. The two stars move apart by 0.10 arcsec a year (5.3
  arcsec in 2014, 6.4 in 2024), so a fit of one source to both holds less of their light each year.
  `neighbour_signal` measured the 2.36 arcsec offset of the NEOWISE position from the star's track and passed: it
  tests for a source that stands still, not for one that moves, and has no limit on the offset itself. No rule
  was changed and no review round has run; the star stays Tier B in the run record.
- **One-star mode** ran on DR4 with no Gaia service on 2026-12-03: 2416540641603369984 in two minutes, Tier C
  with the dip flagged and the five checks open that its DR3 record of halo batch 7 has (one-star mode also flags
  it in `generic_outlier`); not registered.
- **The validation certificates named `dr4` are from a stand-in**, not from the DR4 catalogue: the offline benchmark
  stars with their parallax errors scaled down. The default release changes only after validation on real DR4
  rows, in a commit of its own with a `configs/CHANGELOG.md` entry.
- **The halo sample is a different sample** (see above): about 60% of the DR3 halo stars are not metal-poor by
  DR4's values. Counts, completeness and false-alarm rates measured on DR3 samples do not carry over. The limit of
  -0.8 was chosen for DR3's metallicity scale and has not been looked at again for DR4's.
- **The 5 km/s limit of the radial-velocity check was set on DR3.** DR4 has more transits per star over a longer
  time, so the same limit catches more binaries and may catch more noise. It has not been re-measured.
- **Only the halo region is stored.** The bulge and local regions are read the same way on their first use and
  have not been. One-star mode on a star outside a stored region still needs a TAP service for the DR3
  cross-match rows.
- **A star new in DR4**, without a probable DR3 match (24 of the 10,941 halo stars), has no AllWISE and 2MASS
  photometry through the DR3 cross-match tables and is not in a sample. Matching such stars by position is not
  built.
- **Neighbour cones of a vetted star** (`cone_rows`) read one block of a sky file per star when no service answers,
  about 30 MB. A cone with a further condition (the SPHEREx comparison-star search) has no file route.
