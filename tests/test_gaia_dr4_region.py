"""Offline tests for a Gaia DR4 region read from the release files (oddstar.io.gaia_dr4_region).

Every file and every service answer here is synthetic: Parquet and gzip CSV files written under a temporary folder
stand in for ESA's download server.
"""

from __future__ import annotations

import gzip
import hashlib
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import requests

from oddstar.errors import ArchiveAccessError
from oddstar.io import gaia_dr4 as g4
from oddstar.io import gaia_dr4_region as region
from oddstar.io import live_survey as ls
from oddstar.io import mirror_sample as ms
from oddstar.io.cache import RawCache

from test_gaia_dr4 import _Bulk, _cfg, _Sky4
from test_mirror_sample import AIP, ARI, ESA, _Resp

GAIA_URLS = {ESA, ARI, AIP}


class _Sky5(_Sky4):
    """The DR4 fake sky; with `gaia_down` no Gaia TAP service answers anything (2026-12-02 and 2026-12-03)."""

    def __init__(self) -> None:
        super().__init__()
        self.gaia_down = False
        self.no_allwise: set[int] = set()

    def post(self, url: str, data: dict[str, Any] | None = None, timeout: int = 15, files: Any = None) -> _Resp:
        if self.gaia_down and url in GAIA_URLS:
            self.calls.append((url, (data or {}).get("QUERY", "")))
            return _Resp(429 if url == ESA else 503, "<html>no service</html>", "text/html")
        return super().post(url, data, timeout, files)

    def gaia_calls(self) -> int:
        return sum(1 for u, _ in self.calls if u in GAIA_URLS)


@pytest.fixture()
def sky(monkeypatch: Any) -> _Sky5:
    s = _Sky5()
    monkeypatch.setattr(requests, "post", s.post)
    monkeypatch.setattr(ls, "_tap_endpoint_failures", {})
    monkeypatch.setattr(g4, "_TAP_STATE", {"failures": 0, "skip_until": 0.0})
    monkeypatch.setattr(g4, "_ROW_GROUP_MEMO", {})
    monkeypatch.setattr(region, "_MEMO", {})
    monkeypatch.setattr(region, "FILE_RETRY_WAIT_S", 0.0)
    return s


class _Files(_Bulk):
    """The DR4 Parquet files of `_Bulk` and the gzip CSV files of Gaia DR3's two best-neighbour tables."""

    def __init__(self, sky: _Sky5, folder: Path, monkeypatch: Any) -> None:
        super().__init__(sky, folder, monkeypatch)
        self.streams: list[str] = []
        self.fail_once: set[str] = set()
        self.xroot = folder / "gedr3"
        other = {"allwise": "allwise_oid", "tmass": "clean_tmass_psc_xsc_oid"}
        for table, key in (("allwise", "awn"), ("tmass", "tmn")):
            sub = self.xroot / region.DR3_XMATCH_FOLDERS[table]
            sub.mkdir(parents=True)
            rows = [s[key] for sid, s in sky.stars.items() if not (table == "allwise" and sid in sky.no_allwise)]
            # sorted by the other catalogue's number, not by source_id; a star of another part of the sky between them
            rows = sorted(rows, key=lambda r: str(r["original_ext_source_id"]))
            rows.insert(1, {"source_id": 77, "original_ext_source_id": "J999999.99+999999.9", "number_of_neighbours": 1, "number_of_mates": 0})
            sums = []
            for n, part in enumerate((rows[::2], rows[1::2]), start=1):
                name = f"{table}BestNeighbour{n:04d}.csv.gz"
                lines = [f"source_id,original_ext_source_id,angular_distance,xm_flag,{other[table]},number_of_neighbours,number_of_mates"]
                lines += [f'{r["source_id"]},"{r["original_ext_source_id"]}",0.11966826,8,{i},{r["number_of_neighbours"]},{r["number_of_mates"]}'
                          for i, r in enumerate(part)]
                data = gzip.compress(("\n".join(lines) + "\n").encode())
                (sub / name).write_bytes(data)
                sums.append(f"{hashlib.md5(data).hexdigest()}  {name}")  # noqa: S324
            (sub / "_MD5SUM.txt").write_text("\n".join(sums) + "\n")
        dr4_text = g4._fetch_text

        def text(url: str) -> str:
            if url.startswith(region.DR3_XMATCH_BASE_URL):
                return (self.xroot / url[len(region.DR3_XMATCH_BASE_URL):]).read_text()
            return dr4_text(url)

        monkeypatch.setattr(g4, "_fetch_text", text)
        monkeypatch.setattr(region, "_open_stream", self._stream)

    def _stream(self, url: str) -> Any:
        name = url.rsplit("/", 1)[-1]
        self.streams.append(name)
        if name in self.fail_once:
            self.fail_once.discard(name)
            raise ArchiveAccessError(f"{name}: connection reset", retryable=True)
        return (self.xroot / url[len(region.DR3_XMATCH_BASE_URL):]).open("rb")


def _halo_sky(sky: _Sky5) -> dict[str, int]:
    """Stars at high Galactic latitude; `fast` proper motions give 335 km/s, the default of the fake sky 118 km/s."""
    fast = {"pmra": 100.0, "pmdec": -100.0}
    ids = {
        "a": sky.add(1, 150.0, 60.0, 300, **fast),
        "b": sky.add(2, 150.004, 60.001, 100, **fast),
        "c": sky.add(3, 151.0, 61.0, 200, **fast),
        "renumbered": sky.add(4, 200.0, 40.0, 50, **fast),
        "new": sky.add(5, 210.0, 45.0, 60, **fast),            # no probable DR3 match
        "no_wise": sky.add(6, 220.0, 50.0, 70, **fast),        # no row in Gaia DR3's AllWISE best-neighbour table
        "two_wise": sky.add(7, 30.0, -50.0, 80, aw_nn=2, **fast),
        "slow": sky.add(8, 151.5, 61.5, 10),                   # fails the tangential-velocity cut
        "metal_rich": sky.add(9, 152.0, 62.0, 20, **fast),
        "plane": sky.add(10, 266.4, -29.0, 30, **fast),        # at the Galactic centre
    }
    sky.stars[ids["metal_rich"]]["gaia"]["mh_gspphot"] = -0.5
    sky.renumbered[ids["renumbered"]] = 7
    sky.new_in_dr4.add(ids["new"])
    sky.no_allwise.add(ids["no_wise"])
    return ids


# --------------------------------------------------------------------------------------------------------------


def _sql_selects(where: str, row: dict[str, float]) -> bool:
    """Evaluate a region's WHERE text on one row. A missing value is NaN: every comparison with it is false."""
    expr = re.sub(r"((?:ABS\()?g\.\w+\)?) BETWEEN ([\d.\-]+) AND ([\d.\-]+)", r"(\2 <= \1 <= \3)", " ".join(where.split()))
    expr = expr.replace(" AND ", " and ").replace(" OR ", " or ").replace("ABS(", "abs(").replace("SQRT(", "math.sqrt(")
    expr = re.sub(r"g\.(\w+)", r'row["\1"]', expr)
    try:
        return bool(eval(expr, {"math": math, "row": row}))  # noqa: S307 - the text is the pipeline's own query
    except ZeroDivisionError:
        return False


@pytest.mark.parametrize("reg", ["halo", "bulge", "local"])
def test_the_mask_selects_what_the_query_selects(reg: str) -> None:
    cfg = _cfg()
    where = g4.region_where(ls._region_where_sql(reg, cfg))
    c = {k: float(v) for k, v in cfg.live_ingestion.regions[reg].items()}
    rng = np.random.default_rng(4)
    # a row that passes, then rows with one or two columns moved to an edge of the cut, just past it, or missing
    centre = {
        "halo": {"parallax_over_error": 50.0, "parallax": 2.0, "ruwe": 1.0, "b": -45.0, "phot_g_mean_mag": 12.0, "teff": 5500.0,
                 "mh": -1.5, "pmra": 100.0, "pmdec": -100.0},
        "local": {"parallax_over_error": 50.0, "parallax": 5.0, "ruwe": 1.0, "b": 30.0, "phot_g_mean_mag": 11.0, "teff": 5500.0,
                  "pmra": 100.0, "pmdec": -100.0},
        "bulge": {"l": 355.0, "b": -6.0, "parallax": 0.2, "parallax_over_error": 8.0, "ruwe": 1.0, "phot_g_mean_mag": 12.0, "teff": 4500.0},
    }[reg]
    edges = {
        "parallax_over_error": [c["min_parallax_over_error"]], "parallax": [c["parallax_min_mas"], c["parallax_max_mas"]],
        "ruwe": [c["max_ruwe"]], "phot_g_mean_mag": [c["g_mag_min"], c["g_mag_max"]], "teff": [c["teff_min_k"], c["teff_max_k"]],
        "b": [c.get("min_abs_b_deg", 0.0), -c.get("min_abs_b_deg", 0.0), c.get("abs_b_min_deg", 0.0), -c.get("abs_b_max_deg", 0.0)],
        "mh": [c.get("max_mh_gspphot", 0.0)], "l": [c.get("gal_l_half_width_deg", 0.0), 360.0 - c.get("gal_l_half_width_deg", 0.0)],
        # proper motions that put the tangential velocity at its limit for the centre row's parallax and pmdec = 0
        "pmra": [c.get("min_vtan_kms", 0.0) * centre["parallax"] / 4.74047], "pmdec": [0.0],
    }
    rows = [dict(centre)]
    for _ in range(3000):
        row = dict(centre)
        for name in rng.choice(sorted(centre), size=int(rng.integers(1, 3)), replace=False):
            edge = float(rng.choice(edges[name]))
            row[name] = float(rng.choice([edge, edge - 1e-6, edge + 1e-6, edge * 0.5, edge * 1.5 + 0.1, float("nan"), centre[name]]))
        rows.append(row)
    assert set(centre) == set(region.CUT_COLUMNS[reg])
    mask = region.region_mask(reg, cfg, {name: np.asarray([r[name] for r in rows]) for name in centre})
    want = np.asarray([_sql_selects(where, r) for r in rows])
    assert mask.dtype == bool and (mask == want).all()
    assert 300 < int(want.sum()) < 2700  # both answers are well represented


def test_catalogue_of_a_region_from_the_files(tmp_path: Path, sky: _Sky5, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    ids = _halo_sky(sky)
    files = _Files(sky, tmp_path / "bulk", monkeypatch)
    sky.gaia_down = True
    said: list[str] = []
    got = region.region_catalogue("halo", cfg, cache, progress=said.append, source_workers=3, xmatch_workers=2)
    assert got is not None
    cat, man = got
    d4 = {k: v + sky.renumbered.get(v, 0) for k, v in ids.items()}
    assert set(cat) == {d4[k] for k in ("a", "b", "c", "renumbered", "new", "no_wise", "two_wise")}
    assert sky.gaia_calls() == 0  # nothing was asked of a service
    # only files of sky patches that can hold a halo star are opened
    regions, _ = g4.bulk_files("gaia_source", cache)
    may = {name for name in regions if ms.pixel_may_hold_region("halo", cfg, *g4.region_pixel(name))}
    assert {name.split("_")[1] for name in files.opened if name.startswith("GaiaSource")} == may
    assert cat[d4["a"]]["source"]["teff"] == 5200.0 and cat[d4["a"]]["source"]["ref_epoch"] == 2017.5
    assert set(cat[d4["a"]]["source"]) == set(g4.SOURCE_DR4_COLUMNS)
    # DR3 numbers, also of the star that has a new number; none for the star new in DR4
    assert cat[d4["renumbered"]]["dr3_source_id"] == ids["renumbered"] != d4["renumbered"]
    assert cat[d4["new"]] == {"source": cat[d4["new"]]["source"], "dr3_source_id": None, "allwise_bn": None, "tmass_bn": None}
    # Gaia DR3's own best-neighbour rows, with the columns the TAP query asks for
    assert cat[d4["a"]]["allwise_bn"] == sky.stars[ids["a"]]["awn"] and cat[d4["a"]]["tmass_bn"] == sky.stars[ids["a"]]["tmn"]
    assert cat[d4["two_wise"]]["allwise_bn"]["number_of_neighbours"] == 2
    assert cat[d4["no_wise"]]["allwise_bn"] is None and cat[d4["no_wise"]]["tmass_bn"] is not None
    assert sorted(files.streams) == ["allwiseBestNeighbour0001.csv.gz", "allwiseBestNeighbour0002.csv.gz",
                                     "tmassBestNeighbour0001.csv.gz", "tmassBestNeighbour0002.csv.gz"]
    assert man.release == "dr4_bulk_region_halo" and man.row_count == 7
    assert "7 sources from" in man.query_text and "6 with a probable DR3 match" in man.query_text and "g.mh < -0.8" in man.query_text
    assert any(s.startswith("Gaia DR4 halo star list:") for s in said) and any("allwise best neighbours" in s for s in said)
    index = region.region_index("halo", cfg, cache)
    assert index is not None and [r["source_id"] for r in index[0]] == [d4[k] for k in ("renumbered", "new", "no_wise", "two_wise", "b", "c", "a")]

    # stored: another process reads one record and opens no file
    monkeypatch.setattr(region, "_MEMO", {})
    n_opened, n_streams = len(files.opened), len(files.streams)
    again = region.region_catalogue("halo", cfg, cache, build=False)
    assert again is not None and again[0] == cat and (len(files.opened), len(files.streams)) == (n_opened, n_streams)
    # a region that was not read is not built by a lookup
    assert region.region_catalogue("local", cfg, cache, build=False) is None
    assert (len(files.opened), len(files.streams)) == (n_opened, n_streams)


def test_an_interrupted_read_goes_on_where_it_stopped(tmp_path: Path, sky: _Sky5, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    _halo_sky(sky)
    files = _Files(sky, tmp_path / "bulk", monkeypatch)
    sky.gaia_down = True
    monkeypatch.setattr(region, "FILE_ATTEMPTS", 1)
    files.fail_once.add("tmassBestNeighbour0002.csv.gz")
    with pytest.raises(ArchiveAccessError, match="tmassBestNeighbour0002"):
        region.region_catalogue("halo", cfg, cache, source_workers=1, xmatch_workers=1)
    assert region.region_catalogue("halo", cfg, cache, build=False) is None  # no partial catalogue is stored
    n_opened, n_streams = len(files.opened), len(files.streams)
    got = region.region_catalogue("halo", cfg, cache, source_workers=1, xmatch_workers=1)
    assert got is not None and len(got[0]) == 7
    # only the file that failed is read again
    assert len(files.opened) == n_opened and files.streams[n_streams:] == ["tmassBestNeighbour0002.csv.gz"]
    # a failure is tried again before it is reported
    monkeypatch.setattr(region, "FILE_ATTEMPTS", 3)
    monkeypatch.setattr(region, "_MEMO", {})
    cache2 = RawCache(tmp_path / "raw2", max_cache_gb=1.0)
    files.fail_once.add("allwiseBestNeighbour0001.csv.gz")
    got2 = region.region_catalogue("halo", cfg, cache2, source_workers=1, xmatch_workers=1)
    assert got2 is not None and got2[0] == got[0]


def test_a_file_that_does_not_match_its_checksum_is_refused(tmp_path: Path, sky: _Sky5, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    _halo_sky(sky)
    files = _Files(sky, tmp_path / "bulk", monkeypatch)
    sky.gaia_down = True
    monkeypatch.setattr(region, "FILE_ATTEMPTS", 1)
    sums = files.xroot / region.DR3_XMATCH_FOLDERS["allwise"] / "_MD5SUM.txt"
    sums.write_text(sums.read_text().replace(sums.read_text()[:6], "000000", 1))
    with pytest.raises(ArchiveAccessError, match="MD5"):
        region.region_catalogue("halo", cfg, cache, source_workers=1, xmatch_workers=1)


def test_a_live_sample_without_any_gaia_service(tmp_path: Path, sky: _Sky5, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    ids = _halo_sky(sky)
    files = _Files(sky, tmp_path / "bulk", monkeypatch)
    sky.gaia_down = True
    stars, mans = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="halo")
    d4 = {k: v + sky.renumbered.get(v, 0) for k, v in ids.items()}
    # by random_index; without the star new in DR4, the star without an AllWISE row and the one with two AllWISE neighbours
    assert [s["source_id"] for s in stars] == [str(d4[k]) for k in ("renumbered", "b", "c", "a")]
    assert stars[0]["gaia_dr3_source_id"] == str(ids["renumbered"]) and stars[0]["name"] == f"Gaia DR4 {d4['renumbered']}"
    assert stars[0]["position_epoch_yr"] == 2016.0 and stars[0]["mags"]["W1"] == 10.1
    g = sky.stars[ids["a"]]["gaia"]
    from oddstar.io.physics import angular_separation_arcsec

    assert angular_separation_arcsec(stars[3]["ra_deg"], stars[3]["dec_deg"], g["ra"], g["dec"]) < 1e-4
    assert "dr4_bulk_region_halo" in {m.release for m in mans} and files.streams
    # the index was asked of the services once and the mirrors were probed once; the rows were never asked for
    asked = [q for u, q in sky.calls if u in GAIA_URLS]
    assert asked and all("random_index" in q for q in asked)

    # from now on the stored catalogue answers: no service is asked, no file is opened
    monkeypatch.setattr(region, "_MEMO", {})
    monkeypatch.setattr(g4, "_TAP_STATE", {"failures": 0, "skip_until": 0.0})
    n_gaia, n_opened, n_streams = sky.gaia_calls(), len(files.opened), len(files.streams)
    left, _ = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="halo", exclude_dr3_ids=frozenset({str(ids["renumbered"])}))
    assert [s["source_id"] for s in left] == [str(d4[k]) for k in ("b", "c", "a")]
    later, _ = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="halo", after_random_index=100)
    assert [s["source_id"] for s in later] == [str(d4[k]) for k in ("c", "a")]
    assert (sky.gaia_calls(), len(files.opened), len(files.streams)) == (n_gaia, n_opened, n_streams)


def test_stored_records_answer_before_a_service_is_asked(tmp_path: Path, sky: _Sky5, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    ids = _halo_sky(sky)
    _Files(sky, tmp_path / "bulk", monkeypatch)
    sky.gaia_down = True
    assert region.region_catalogue("halo", cfg, cache) is not None
    sky.gaia_down = False  # the services answer again
    rows, mans = g4.source_rows([ids["a"], ids["new"]], cfg, cache)
    assert set(rows) == {ids["a"], ids["new"]} and rows[ids["a"]]["teff_gspphot"] == 5200.0 and rows[ids["a"]]["ref_epoch"] == 2017.5
    assert [m.release for m in mans] == ["dr4_bulk_region_halo"]
    links, _ = g4.dr3_ids([ids["a"], ids["new"], ids["renumbered"] + 7], cfg, cache)
    assert links == {ids["a"]: ids["a"], ids["renumbered"] + 7: ids["renumbered"]}
    awn, tmn, bn_mans = ms.dr3_best_neighbours([ids["a"], ids["no_wise"]], cache, cfg)
    assert awn == {ids["a"]: sky.stars[ids["a"]]["awn"]} and set(tmn) == {ids["a"], ids["no_wise"]}
    assert [m.release for m in bn_mans] == ["dr4_bulk_region_halo"] and sky.gaia_calls() == 0
    # a star outside the catalogue is asked for as before
    slow = ids["slow"]
    rows, mans = g4.source_rows([ids["a"], slow], cfg, cache)
    assert set(rows) == {ids["a"], slow} and {m.release for m in mans} == {"dr4_bulk_region_halo", "dr4_source"}
    awn, _, bn_mans = ms.dr3_best_neighbours([ids["a"], slow], cache, cfg)
    assert set(awn) == {ids["a"], slow} and "dr3_mirror_allwise_bn" in {m.release for m in bn_mans}
    # without cfg nothing stored is consulted
    awn, _, bn_mans = ms.dr3_best_neighbours([ids["a"]], cache)
    assert set(awn) == {ids["a"]} and {m.release for m in bn_mans} == {"dr3_mirror_allwise_bn", "dr3_mirror_tmass_bn"}
