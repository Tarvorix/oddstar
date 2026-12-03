"""Offline tests for Gaia DR4 in the live pipeline (oddstar.io.gaia_dr4).

The catalogue values of Gaia DR3/DR4 2313527259757898240 below were read on 2026-12-03 from the DR4 bulk file
`GaiaSource_400_001_001.parquet` and from the star's stored DR3 record. Every file and every service answer in these
tests is synthetic.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import requests

from oddstar.config import load_config
from oddstar.errors import ArchiveAccessError
from oddstar.io import gaia_dr4 as g4
from oddstar.io import live_survey as ls
from oddstar.io import mirror_sample as ms
from oddstar.io.cache import RawCache
from oddstar.io.physics import angular_separation_arcsec, propagate_position
from oddstar.run_records import dr3_searched_ids

from test_mirror_sample import AIP, ARI, ESA, ROOT, _Resp, _sid_at, _Sky, _tap_json

REAL_ID = 2313527259757898240
REAL_DR4 = {"ra": 0.47474677023850526, "dec": -32.79092895979128, "pmra": -41.421356152965835, "pmdec": -142.31628252816722, "ref_epoch": 2017.5}
REAL_DR3_POSITION = (0.474767309968173, -32.79086966181948)


def _cfg(release: str = "dr4") -> Any:
    return load_config(ROOT / "configs" / "default.yaml", gaia_release_override=release)[0]


def _dr4_number(sky: "_Sky4", dr3_id: int) -> int:
    return dr3_id + sky.renumbered.get(dr3_id, 0)


class _Sky4(_Sky):
    """The fake sky of the mirror tests with the DR4 tables beside the DR3 ones.

    A star's DR4 row holds its position at 2017.5 and DR4's column names. `renumbered` stars have another number in
    DR4; `new_in_dr4` stars have no probable DR3 match. `dr4_tap_down` makes every service refuse a DR4 query.
    """

    def __init__(self) -> None:
        super().__init__()
        self.renumbered: dict[int, int] = {}
        self.new_in_dr4: set[int] = set()
        self.dr4_tap_down = False
        self.meta: dict[int, dict[str, Any]] = {}

    def dr4_source(self, dr3_id: int) -> dict[str, Any]:
        g = self.stars[dr3_id]["gaia"]
        ra, dec = propagate_position(g["ra"], g["dec"], g["pmra"], g["pmdec"], 2016.0, 2017.5)
        row = {c: g.get(c) for c in ("l", "b", "parallax", "parallax_error", "parallax_over_error", "pmra", "pmdec", "ruwe",
                                     "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "random_index")}
        row.update({"source_id": _dr4_number(self, dr3_id), "ra": ra, "dec": dec, "teff": g["teff_gspphot"], "logg": g["logg_gspphot"],
                    "mh": g["mh_gspphot"], "ebpminrp": g["ebpminrp_gspphot"], "ref_epoch": 2017.5, "ap_origin": "ap_xp",
                    "extinction_origin": "ap_xp", "phot_variable_flag": "NON_VARIABLE", "phot_variable_best_class": None,
                    "unreliable_astrometry": False, "radial_velocity_error": 2.1, "rv_nb_transits": 54})
        return row

    def links(self) -> list[dict[str, Any]]:
        out = []
        for dr3_id in self.stars:
            d4 = _dr4_number(self, dr3_id)
            if dr3_id not in self.new_in_dr4:
                out.append({"source_id": d4, "dr3_source_id": dr3_id, "angular_distance": 0.03, "magnitude_difference": 0.01, "probable_match": True})
            # a fainter DR3 neighbour that is not the same object
            out.append({"source_id": d4, "dr3_source_id": dr3_id + 999, "angular_distance": 1.4, "magnitude_difference": 3.0, "probable_match": False})
        return out

    def post(self, url: str, data: dict[str, Any] | None = None, timeout: int = 15, files: Any = None) -> _Resp:
        q = (data or {}).get("QUERY", "")
        if "gaiadr4." not in q:
            # IRSA matches by position; the label of an uploaded position is the star's DR4 number
            alias = {_dr4_number(self, i): self.stars[i] for i in self.renumbered if files is not None}
            self.stars.update(alias)
            try:
                return super().post(url, data, timeout, files)
            finally:
                for k in alias:
                    del self.stars[k]
        self.calls.append((url, q))
        if url == ESA:
            return _Resp(429, "<html>SERVICE ERROR - 429</html>", "text/html")
        if url == AIP or self.dr4_tap_down:
            return _Resp(503, "<html>Service Unavailable</html>", "text/html")
        assert url == ARI
        sources = {_dr4_number(self, i): self.dr4_source(i) for i in self.stars}
        ids_m = re.search(r"(dr3_source_id|source_id) IN \(([\d, ]+)\)", q)
        ids = [int(x) for x in ids_m.group(2).split(",")] if ids_m else []
        if "dr3_neighbourhood" in q:
            cols = ["source_id", "dr3_source_id", "angular_distance", "magnitude_difference", "probable_match"]
            return _Resp(200, _tap_json([r for r in self.links() if r[ids_m.group(1)] in ids], cols))  # type: ignore[union-attr]
        if "all_source_flags" in q:
            sid = int(re.search(r"g\.source_id = (\d+)", q).group(1))  # type: ignore[union-attr]
            row = {**sources[sid], "non_single_star": 0, "rv_single_method_used": 2, "rv_chisq_pvalue": 0.0, "rv_amplitude_robust": 268.5,
                   **self.meta.get(sid, {})}
            cols = ["source_id", "radial_velocity_error", "rv_nb_transits", "phot_variable_flag", "phot_variable_best_class",
                    "non_single_star", "rv_single_method_used", "rv_chisq_pvalue", "rv_amplitude_robust"]
            return _Resp(200, _tap_json([row], cols))
        cone = re.search(r"CIRCLE\('ICRS', ([\d.\-]+), ([\d.\-]+), ([\d.]+)\)", q)
        if cone:
            ra, dec, rad = map(float, cone.groups())
            cols = re.search(r"SELECT (.+?) FROM", q).group(1).split(", ")  # type: ignore[union-attr]
            rows = [r for r in sources.values() if angular_separation_arcsec(ra, dec, r["ra"], r["dec"]) <= rad * 3600.0]
            return _Resp(200, _tap_json(rows, cols))
        if ids_m:
            return _Resp(200, _tap_json([sources[i] for i in ids if i in sources], list(g4.SOURCE_DR4_COLUMNS)))
        key = "source_id" if "ORDER BY g.source_id" in q else "random_index"
        return _Resp(200, _tap_json(sorted(sources.values(), key=lambda r: r[key]), ["source_id", key]))


@pytest.fixture()
def sky(monkeypatch: Any) -> _Sky4:
    s = _Sky4()
    monkeypatch.setattr(requests, "post", s.post)
    monkeypatch.setattr(ls, "_tap_endpoint_failures", {})
    monkeypatch.setattr(g4, "_TAP_STATE", {"failures": 0, "skip_until": 0.0})
    monkeypatch.setattr(g4, "_ROW_GROUP_MEMO", {})
    return s


class _Bulk:
    """The DR4 bulk files of a fake sky, written under a temporary folder and read in place of the download server."""

    def __init__(self, sky: _Sky4, folder: Path, monkeypatch: Any) -> None:
        self.reads: list[tuple[str, int, tuple[str, ...]]] = []
        self.opened: list[str] = []
        self.root = folder
        sources = sorted((sky.dr4_source(i) for i in sky.stars), key=lambda r: r["source_id"])
        flags = [{"source_id": r["source_id"], "non_single_star": 0} for r in sources]
        rvs = [{"source_id": r["source_id"], "rv_single_method_used": 2, "rv_chisq_pvalue": 0.0, "rv_amplitude_robust": 268.5,
                **sky.meta.get(r["source_id"], {})} for r in sources]
        links = sorted(sky.links(), key=lambda r: (r["source_id"], r["dr3_source_id"]))
        for table, name, rows in (("gaia_source", "GaiaSource", sources), ("dr3_neighbourhood", "Dr3Neighbourhood", links),
                                  ("all_source_flags", "AllSourceFlags", flags), ("all_source_rvs", "AllSourceRvs", rvs)):
            by_region: dict[str, list[dict[str, Any]]] = {}
            for r in rows:
                by_region.setdefault(g4.region_path(r["source_id"])[:3], []).append(r)
            lines = []
            for reg, part in sorted(by_region.items()):
                rel = f"data/region={reg}/sector_001/{name}_{reg}_001_001.parquet"
                path = folder / g4.BULK_FOLDERS[table] / rel
                path.parent.mkdir(parents=True, exist_ok=True)
                pq.write_table(pa.Table.from_pylist(part), path, row_group_size=2)  # several row groups, sorted by source_id
                lines.append(f"./{rel}\t{path.stat().st_size}")
            (folder / g4.BULK_FOLDERS[table] / "_data_file_sizes.txt").write_text("\n".join(lines) + "\n")
        monkeypatch.setattr(g4, "_fetch_text", lambda url: (folder / url[len(g4.BULK_BASE_URL):]).read_text())
        monkeypatch.setattr(g4, "_open_parquet", self._open)

    def _open(self, url: str) -> Any:
        outer = self
        self.opened.append(url.rsplit("/", 1)[-1])

        class _File:
            def __init__(self) -> None:
                self.pf = pq.ParquetFile(outer.root / url[len(g4.BULK_BASE_URL):])
                self.metadata, self.schema_arrow = self.pf.metadata, self.pf.schema_arrow

            def read_row_group(self, group: int, columns: list[str]) -> Any:
                outer.reads.append((url.rsplit("/", 1)[-1], group, tuple(columns)))
                return self.pf.read_row_group(group, columns=columns)

        return _File()


def _three_stars(sky: _Sky4) -> tuple[int, int, int]:
    a = sky.add(1, 150.0, 60.0, 300, pmra=400.0, pmdec=-900.0)   # a fast star: 1.5 arcsec in 1.5 years
    b = sky.add(2, 150.004, 60.001, 100)                          # 8 arcsec from it
    c = sky.add(3, 151.0, 61.0, 200)
    return a, b, c


# --------------------------------------------------------------------------------------------------------------


def test_region_names_and_pixels() -> None:
    assert g4.region_path(REAL_ID) == "4000312212121"
    assert g4.region_pixel("400") == (2, 64) and g4.region_pixel("B333") == (3, 11 * 64 + 63)
    regions = {"400": ["a"], "4001": ["never: 400 is not split"], "70001": ["b"]}
    assert g4._region_of(g4.region_path(REAL_ID), regions) == "400"
    assert g4._region_of("9" + "0" * 12, regions) is None
    # the region of a star is the HEALPix pixel its number names: its centre is within a pixel radius of the star
    level, pix = g4.region_pixel("400")
    c_ra, c_dec = ms.healpix_nested_centre(level, pix)
    assert angular_separation_arcsec(REAL_DR4["ra"], REAL_DR4["dec"], c_ra, c_dec) / 3600.0 < 57.3 * g4.PIXEL_RADIUS_TIMES_NSIDE / 4
    assert "400" in g4._regions_near(REAL_DR4["ra"], REAL_DR4["dec"], 0.02, regions)


def test_a_dr4_row_is_moved_to_the_dr3_epoch() -> None:
    raw = {"source_id": REAL_ID, **REAL_DR4, "teff": 5957.4, "logg": 4.57, "mh": -0.738, "ebpminrp": 0.0398, "ap_origin": "ap_xp",
           "extinction_origin": "ap_xp", "parallax": 2.05, "random_index": 36738803}
    row = g4.to_pipeline_row(raw)
    # 222 mas from the DR3 position as catalogued, 0.03 mas after the move
    assert angular_separation_arcsec(REAL_DR4["ra"], REAL_DR4["dec"], *REAL_DR3_POSITION) * 1000 == pytest.approx(222.3, abs=0.5)
    assert angular_separation_arcsec(row["ra"], row["dec"], *REAL_DR3_POSITION) * 1000 < 0.1
    assert (row["ra_dr4"], row["dec_dr4"], row["ref_epoch"]) == (REAL_DR4["ra"], REAL_DR4["dec"], 2017.5)
    assert row["teff_gspphot"] == 5957.4 and row["mh_gspphot"] == -0.738 and row["ebpminrp_gspphot"] == 0.0398 and row["ap_origin"] == "ap_xp"
    assert set(g4.SOURCE_COLUMNS) == set(ms.GAIA_COLUMNS)  # the names the DR3 row code reads
    back = g4.position_at_dr4_epoch(row["ra"], row["dec"], REAL_DR4["pmra"], REAL_DR4["pmdec"])
    assert angular_separation_arcsec(*back, REAL_DR4["ra"], REAL_DR4["dec"]) * 1000 < 0.01
    # no proper motion: not moved
    still = g4.to_pipeline_row({"source_id": 1, "ra": 10.0, "dec": 5.0, "pmra": None, "pmdec": None})
    assert (still["ra"], still["dec"]) == (10.0, 5.0)

    star = ls._row_to_star_dict({**row, "dr3_source_id": REAL_ID, "phot_g_mean_mag": 13.66, "phot_bp_mean_mag": 13.96, "phot_rp_mean_mag": 13.19,
                                 "j_m": 12.6, "h_m": 12.3, "ks_m": 12.2, "w1mpro": 12.1, "w2mpro": 12.1, "w3mpro": 12.0, "w4mpro": 9.0},
                                gaia_release="dr4")
    assert star["name"] == f"Gaia DR4 {REAL_ID}" and star["gaia_dr3_source_id"] == str(REAL_ID) and star["gaia_release"] == "dr4"
    assert star["position_epoch_yr"] == 2016.0 and star["gaia_ref_epoch_yr"] == 2017.5 and star["ra_deg_dr4"] == REAL_DR4["ra"]
    assert star["teff_k_source"] == "gaia_dr4_ap_xp" and star["ebv_star_source"] == "gaia_dr4_ap_xp"
    assert angular_separation_arcsec(star["ra_deg"], star["dec_deg"], *REAL_DR3_POSITION) * 1000 < 0.1
    dr3_star = ls._row_to_star_dict({**row, "j_m": 12.6, "h_m": 12.3, "ks_m": 12.2, "w1mpro": 12.1, "w2mpro": 12.1, "w3mpro": 12.0,
                                     "w4mpro": 9.0, "phot_g_mean_mag": 13.66, "phot_bp_mean_mag": 13.96, "phot_rp_mean_mag": 13.19}, gaia_release="dr3")
    assert dr3_star["name"] == f"Gaia DR3 {REAL_ID}" and "gaia_dr3_source_id" not in dr3_star and dr3_star["teff_k_source"] == "gspphot"


def test_the_dr3_query_texts_did_not_change() -> None:
    """A stored DR3 answer is found by the text of its query: the DR3 texts must stay what they were."""
    cfg3 = _cfg("dr3")
    where = ls._region_where_sql("halo", cfg3)
    idx = " ".join(f"SELECT g.source_id, g.random_index FROM gaiadr3.gaia_source AS g WHERE {where}".split())
    assert hashlib.sha256(idx.encode()).hexdigest()[:16] == hashlib.sha256(g4.index_query(where).replace(
        "gaiadr4.", "gaiadr3.").replace("g.teff ", "g.teff_gspphot ").replace("g.mh ", "g.mh_gspphot ").encode()).hexdigest()[:16]
    assert "g.teff_gspphot BETWEEN" in idx and "g.mh_gspphot <" in idx
    d4 = g4.index_query(where)
    assert "FROM gaiadr4.gaia_source AS g" in d4 and "g.teff BETWEEN" in d4 and "g.mh <" in d4 and "gspphot" not in d4
    assert "gaiadr3.gaia_source AS g" in ls._join_and_phot_cuts_sql() and "g.teff_gspphot" in ls._select_columns_sql()
    assert not g4.is_dr4(cfg3) and g4.is_dr4(_cfg("dr4"))


def test_bulk_read_takes_only_the_row_group_that_holds_the_star(tmp_path: Path, sky: _Sky4, monkeypatch: Any) -> None:
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    a, b, c = _three_stars(sky)
    extra = [sky.add(10 + i, 150.0 + 0.01 * i, 60.0, 1000 + i) for i in range(1, 6)]
    bulk = _Bulk(sky, tmp_path / "bulk", monkeypatch)
    rows, mans = g4.bulk_rows_by_id("gaia_source", [a], ("ra", "dec", "teff"), cache)
    assert [r["source_id"] for r in rows] == [a] and rows[0]["teff"] == 5200.0
    name = f"GaiaSource_{g4.region_path(a)[:3]}_001_001.parquet"
    assert [(f, cols) for f, _, cols in bulk.reads] == [(name, ("source_id", "ra", "dec", "teff"))]  # one row group of several
    assert pq.ParquetFile(next((tmp_path / "bulk").rglob(name))).metadata.num_row_groups > 1
    assert [m.release for m in mans] == ["dr4_bulk_files_gaia_source", "dr4_bulk_gaia_source"] and name in mans[1].query_text
    # the same request again reads the stored rows; a number no file holds gives no row
    n = len(bulk.reads)
    again, _ = g4.bulk_rows_by_id("gaia_source", [a], ("ra", "dec", "teff"), cache)
    assert again == rows and len(bulk.reads) == n
    assert g4.bulk_rows_by_id("gaia_source", [a + 12345], ("ra",), cache)[0] == []
    assert g4.bulk_rows_by_id("gaia_source", [5 << 59], ("ra",), cache)[0] == []  # a region with no file
    # the link table is searched by DR3 number through the whole region file
    sky.renumbered[c] = 7
    _Bulk(sky, tmp_path / "bulk2", monkeypatch)
    links, _ = g4.bulk_rows_by_id("dr3_neighbourhood", [c], ("source_id", "probable_match"), cache, id_column="dr3_source_id")
    assert [(r["source_id"], r["dr3_source_id"], r["probable_match"]) for r in links] == [(c + 7, c, True)]
    assert len(extra) == 5


def test_bulk_cone_and_the_move_to_2016(tmp_path: Path, sky: _Sky4, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    a, b, c = _three_stars(sky)
    _Bulk(sky, tmp_path / "bulk", monkeypatch)
    sky.dr4_tap_down = True
    ga, gb = sky.stars[a]["gaia"], sky.stars[b]["gaia"]
    sep_2016 = angular_separation_arcsec(ga["ra"], ga["dec"], gb["ra"], gb["dec"])
    rows, mans = g4.cone_rows(ga["ra"], ga["dec"], 12.0, ("phot_g_mean_mag",), cfg, cache, pmra=ga["pmra"], pmdec=ga["pmdec"])
    assert [r["source_id"] for r in rows] == [a, b] and mans[-1].release == "dr4_bulk_gaia_source"
    by_id = {r["source_id"]: r for r in rows}
    # every row is back at 2016.0: the target at its own place, the neighbour at its 2016.0 separation
    assert angular_separation_arcsec(ga["ra"], ga["dec"], by_id[a]["ra"], by_id[a]["dec"]) < 1e-4
    assert angular_separation_arcsec(ga["ra"], ga["dec"], by_id[b]["ra"], by_id[b]["dec"]) == pytest.approx(sep_2016, abs=1e-4)
    # at 2017.5 the fast target is 1.5 arcsec away from where it was
    assert angular_separation_arcsec(ga["ra"], ga["dec"], by_id[a]["ra_dr4"], by_id[a]["dec_dr4"]) == pytest.approx(1.477, abs=0.01)
    # a radius smaller than the neighbour's 2016.0 separation leaves it out, although it is inside the padded cone
    assert sep_2016 > 7.0
    near, _ = g4.cone_rows(ga["ra"], ga["dec"], sep_2016 - 0.5, ("phot_g_mean_mag",), cfg, cache, pmra=ga["pmra"], pmdec=ga["pmdec"])
    assert [r["source_id"] for r in near] == [a]
    # a row group whose stars are all far from the cone is not read: `far` is in the same file, some degrees away
    far_pos = next((ra, dec) for ra in (153.0, 156.0, 159.0, 147.0, 144.0) for dec in (63.0, 66.0, 57.0, 54.0)
                   if g4.region_path(_sid_at(ra, dec, 9))[:3] == g4.region_path(a)[:3])
    far = sky.add(9, *far_pos, 400)
    monkeypatch.setattr(g4, "_ROW_GROUP_MEMO", {})
    bulk2 = _Bulk(sky, tmp_path / "bulk_far", monkeypatch)
    wide, _ = g4.cone_rows(ga["ra"], ga["dec"], 13.0, ("phot_g_mean_mag",), cfg, cache, pmra=ga["pmra"], pmdec=ga["pmdec"])
    assert [r["source_id"] for r in wide] == [a, b]
    name = f"GaiaSource_{g4.region_path(a)[:3]}_001_001.parquet"
    n_groups = pq.ParquetFile(next((tmp_path / "bulk_far").rglob(name))).metadata.num_row_groups
    assert 1 <= len([r for r in bulk2.reads if r[0] == name]) < n_groups
    assert g4._id_range_near(far, far, *far_pos, 0.01) and not g4._id_range_near(far, far, ga["ra"], ga["dec"], 0.01)
    # a further condition cannot be applied to the bulk files: the failure is reported, not a list without it
    with pytest.raises(ArchiveAccessError):
        g4.cone_rows(ga["ra"], ga["dec"], 12.0, (), cfg, cache, where="phot_bp_mean_mag - phot_rp_mean_mag BETWEEN 0.5 AND 1.0")


def test_a_service_is_asked_first_and_the_bulk_files_when_none_answers(tmp_path: Path, sky: _Sky4, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    a, b, c = _three_stars(sky)
    bulk = _Bulk(sky, tmp_path / "bulk", monkeypatch)
    rows, mans = g4.source_rows([a, b], cfg, cache)
    assert set(rows) == {a, b} and [m.release for m in mans] == ["dr4_source"] and not bulk.opened
    assert angular_separation_arcsec(rows[a]["ra"], rows[a]["dec"], sky.stars[a]["gaia"]["ra"], sky.stars[a]["gaia"]["dec"]) < 1e-4
    cone, _ = g4.cone_rows(rows[a]["ra"], rows[a]["dec"], 12.0, ("phot_g_mean_mag",), cfg, cache, pmra=rows[a]["pmra"], pmdec=rows[a]["pmdec"])
    assert [r["source_id"] for r in cone] == [a, b]
    asked = re.search(r"CIRCLE\('ICRS', ([\d.]+), ([\d.]+), ([\d.]+)\)", sky.calls[-1][1])
    assert asked is not None and float(asked.group(3)) == pytest.approx((12.0 + g4.CONE_PAD_ARCSEC) / 3600.0, abs=1e-6)
    # the cone is laid where the star is in the DR4 tables
    d4 = sky.dr4_source(a)
    assert angular_separation_arcsec(float(asked.group(1)), float(asked.group(2)), d4["ra"], d4["dec"]) < 0.01

    sky.dr4_tap_down = True
    n = len(sky.calls)
    rows_c, mans_c = g4.source_rows([c], cfg, cache)
    assert set(rows_c) == {c} and mans_c[-1].release == "dr4_bulk_gaia_source" and bulk.opened
    assert len(sky.calls) > n
    # after a round with no answer the services are not asked again for a while; a stored answer is still used
    n = len(sky.calls)
    links, l_mans = g4.dr3_ids([a, c], cfg, cache)
    assert links == {a: a, c: c} and len(sky.calls) == n and l_mans[-1].release == "dr4_bulk_dr3_neighbourhood"
    stored, s_mans = g4.source_rows([a, b], cfg, cache)
    assert set(stored) == {a, b} and [m.release for m in s_mans] == ["dr4_source"] and len(sky.calls) == n
    assert rows_c[c]["teff_gspphot"] == rows[a]["teff_gspphot"] == 5200.0


def test_links_between_dr3_and_dr4_numbers(tmp_path: Path, sky: _Sky4) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    a, b, c = _three_stars(sky)
    sky.renumbered[b] = 7
    sky.new_in_dr4.add(c)
    assert g4.dr3_ids([a, b + 7, c], cfg, cache)[0] == {a: a, b + 7: b}  # c has only a neighbour that is not a match
    assert g4.dr4_ids([a, b, c, a + 999], cfg, cache)[0] == {a: a, b: b + 7}


def test_velocity_amplitude_only_where_dr3_gave_one(tmp_path: Path, sky: _Sky4, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    a, b, c = _three_stars(sky)
    sky.meta[b] = {"rv_single_method_used": 1, "rv_amplitude_robust": 3.2, "rv_chisq_pvalue": 0.4}
    faint, _ = g4.meta_row(a, cfg, cache)
    bright, _ = g4.meta_row(b, cfg, cache)
    assert faint is not None and bright is not None
    # method 2 (a faint star): DR4 lists an amplitude of hundreds of km/s; it is not passed on as the star's scatter
    assert faint["rv_method_used"] == 2 and faint["rv_amplitude_robust"] is None and faint["rv_amplitude_robust_dr4"] == 268.5
    assert bright["rv_method_used"] == 1 and bright["rv_amplitude_robust"] == 3.2
    assert faint["non_single_star"] == 0 and faint["rv_nb_transits"] == 54 and faint["phot_variable_flag"] == "NON_VARIABLE"
    # the same from the bulk files
    _Bulk(sky, tmp_path / "bulk", monkeypatch)
    sky.dr4_tap_down = True
    monkeypatch.setattr(g4, "_TAP_STATE", {"failures": 0, "skip_until": 0.0})
    c_meta, mans = g4.meta_row(c, cfg, cache)
    assert c_meta is not None and c_meta["rv_amplitude_robust"] is None and c_meta["rv_amplitude_robust_dr4"] == 268.5 and c_meta["non_single_star"] == 0
    assert {m.release for m in mans} >= {"dr4_bulk_gaia_source", "dr4_bulk_all_source_flags", "dr4_bulk_all_source_rvs"}
    assert g4.meta_row(c + 5, cfg, cache)[0] is None


def test_sample_rows_under_dr4(tmp_path: Path, sky: _Sky4) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    a, b, c = _three_stars(sky)
    two_wise = sky.add(4, 152.0, 62.0, 50, aw_nn=2)   # fails the cross-match cut of its DR3 number
    new = sky.add(5, 153.0, 63.0, 60)                  # no probable DR3 match
    sky.renumbered[b] = 7
    sky.new_in_dr4.add(new)
    rows, mans = ms.joined_rows_from_mirror([a, b + 7, c, two_wise, new], cfg, cache)
    assert [r["source_id"] for r in rows] == [b + 7, c, a]  # by random_index
    by_id = {r["source_id"]: r for r in rows}
    assert by_id[b + 7]["dr3_source_id"] == b and by_id[b + 7]["wise_designation"] == sky.stars[b]["aw"]["designation"]
    assert by_id[a]["ref_epoch"] == 2017.5 and by_id[a]["ap_origin"] == "ap_xp" and by_id[a]["w1mpro"] == 10.1
    # the DR3 cross-match tables were asked with the DR3 number, under the cache label of the DR3 mirror route
    asked = [q for _, q in sky.calls if "gaiadr3.allwise_best_neighbour" in q]
    assert asked and str(b) in asked[0] and str(b + 7) not in asked[0]
    assert {"dr4_source", "dr4_dr3_neighbourhood", "dr3_mirror_allwise_bn", "dr3_mirror_tmass_bn"} <= {m.release for m in mans}
    star = ls._row_to_star_dict(by_id[b + 7], gaia_release="dr4")
    assert star["source_id"] == str(b + 7) and star["gaia_dr3_source_id"] == str(b) and star["name"] == f"Gaia DR4 {b + 7}"
    g = sky.stars[b]["gaia"]
    assert angular_separation_arcsec(star["ra_deg"], star["dec_deg"], g["ra"], g["dec"]) < 1e-4
    # the AllWISE cone was laid from the 2016.0 position, as under DR3
    up = next(m for m in mans if m.release == "allwise_upload")
    assert "TAP_UPLOAD.up: 3 positions" in up.query_text


def test_a_dr4_batch_leaves_out_stars_searched_under_dr3(tmp_path: Path, sky: _Sky4) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    ids = [sky.add(i, 150.0 + i, 60.0, 100 * i) for i in range(1, 15)]
    sky.renumbered[ids[1]] = 3
    every, mans = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="halo")
    assert [s["source_id"] for s in every] == [str(ids[0]), str(ids[1] + 3), *map(str, ids[2:10])]
    assert all(s["name"].startswith("Gaia DR4 ") and s["gaia_release"] == "dr4" for s in every)
    index = [q for _, q in sky.calls if q.startswith("SELECT g.source_id, g.random_index FROM gaiadr4.gaia_source AS g WHERE")]
    assert index and "g.mh <" in index[0] and "gspphot" not in index[0]
    assert not any("gaiadr1." in q for _, q in sky.calls)  # no single join is tried under DR4
    # stars of a DR3 sample are left out by their DR3 number, also the one with a new number in DR4
    left, _ = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="halo", exclude_dr3_ids=frozenset({str(ids[0]), str(ids[1])}))
    assert [s["source_id"] for s in left] == [*map(str, ids[2:12])]
    # the cursor of a later batch is DR4's random_index
    later, _ = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="halo", after_random_index=1000)
    assert [s["source_id"] for s in later] == [*map(str, ids[10:])]
    # the local cut, read in slices of source_id
    local, _ = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="local")
    assert len(local) == 10 and [int(s["source_id"]) for s in local] == sorted(int(s["source_id"]) for s in local)
    assert len(mans) > 3


def test_dr3_searched_numbers_come_from_dr3_runs_only(tmp_path: Path) -> None:
    reg = tmp_path / "registry"
    (reg / "runs").mkdir(parents=True)
    (reg / "samples").mkdir()
    (reg / "samples" / "aaaa.json").write_text(json.dumps({"source_ids": ["11", "22", "USNO-B1 0123-0456"]}))
    (reg / "samples" / "bbbb.json").write_text(json.dumps({"source_ids": ["22", "33"]}))
    (reg / "runs" / "old.json").write_text(json.dumps({"searches": [{"gaia_release": "dr3", "sample": {"file": "samples/aaaa.json"}}]}))
    (reg / "runs" / "new.json").write_text(json.dumps({"searches": [{"gaia_release": "dr4", "sample": {"file": "samples/bbbb.json"}}]}))
    (reg / "runs" / "broken.json").write_text("{")
    assert dr3_searched_ids(tmp_path) == frozenset({"11", "22"})
    assert dr3_searched_ids(tmp_path / "nowhere") == frozenset()
