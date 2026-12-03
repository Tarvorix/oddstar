# Gaia DR4

Gaia DR4 opened on 2026-12-02. The pipeline can read it with `--release dr4`. The default release in
`configs/default.yaml` is still `dr3`: no full DR4 run has been made yet (see "What is not done").

Code: `src/oddstar/io/gaia_dr4.py`. Tests: `tests/test_gaia_dr4.py`. Under `--release dr3` the pipeline does not
enter that module, and every DR3 query text is what it was, so a stored DR3 answer is still found in the raw cache.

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

Two things have no bulk-file route and need a TAP service:

- **The list of halo, bulge or local stars** (the index a live sample starts from). The halo cut covers 628 files
  of 122 GB.
- **The DR3 cross-match tables** to AllWISE and 2MASS. They are not published as files in this form.

## Running it

```
oddstar inspect "Gaia DR3 2313527259757898240" --live --release dr4
oddstar search optical_dips --live --region halo --release dr4 --skip-searched
```

- One-star mode takes a DR4 number, or a DR3 number written as `Gaia DR3 <number>`, which it translates.
- `--skip-searched` leaves out of a live DR4 sample every star whose DR3 number is in the committed sample of a DR3
  run (`registry/samples/`), so a DR4 batch holds only stars no batch has searched. It does nothing under DR3.
- `--after-random-index` works as before, but DR4's `random_index` is a new shuffle. A cursor from a DR3 batch does
  not mean the same thing under DR4. Start a DR4 series at the beginning and use `--skip-searched`.

## What is not done

- **No full run on real DR4 yet.** On 2026-12-02 and 2026-12-03 the ESA archive answered every query with "too many
  requests" and both mirrors were down. The reads above (star row, link to DR3 both ways, flags, neighbour cone)
  were checked on real data through the files. A sample search and one-star mode also need the star list and the
  DR3 cross-match tables, which need a service.
- **The validation certificates named `dr4` are from a stand-in**, not from the DR4 catalogue: the offline benchmark
  stars with their parallax errors scaled down. Validation on real DR4 rows comes first; the default release changes
  after it, in a commit of its own with a `configs/CHANGELOG.md` entry.
- **The 5 km/s limit of the radial-velocity check was set on DR3.** DR4 has more transits per star over a longer
  time, so the same limit catches more binaries and may catch more noise. It has not been re-measured.
- **Sample membership changes.** The halo cut uses metallicity and temperature, and DR4's values differ from
  DR3's: 2313527259757898240 has [M/H] = -0.74 in DR4 and is outside the halo cut (below -0.8) that it passed under
  DR3. Counts and completeness measured on DR3 samples do not carry over.
- **A star new in DR4**, without a probable DR3 match, cannot get AllWISE and 2MASS photometry through the DR3
  cross-match tables. Matching such stars by position is not built.
