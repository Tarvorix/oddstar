"""Offline tests for the sample route that does not need the ESA Gaia archive (oddstar.io.mirror_sample)."""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any

import pytest
import requests

from oddstar.config import load_config
from oddstar.errors import ArchiveAccessError
from oddstar.io import live_survey as ls
from oddstar.io import mirror_sample as ms
from oddstar.io.cache import RawCache

ROOT = Path(__file__).resolve().parents[1]
ESA, ARI, AIP = ls.GAIA_TAP_URLS

# Real Gaia DR3 stars: source_id, ra, dec, Galactic latitude (from their dossiers)
REAL_STARS = (
    (5628404318169472, 43.54827286, 5.88271224, -45.61),
    (1111149103659931264, 115.85563, 72.80826, 29.65),
    (4120051454339127808, 264.67916, -19.28223, 6.40),
    (3899891606837752576, 179.57271, 8.37526, 67.42),
    (2427069874188580480, 9.63321, -8.31170, -70.94),
)


def _cfg() -> Any:
    return load_config(ROOT / "configs" / "default.yaml")[0]


def _sep_deg(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    a1, d1, a2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(a1 - a2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def test_source_id_names_the_pixel_the_star_lies_in() -> None:
    """The high bits of a real source_id give a level-12 pixel whose centre is within a pixel of the star, and the
    Galactic latitude of real stars comes out as published."""
    for sid, ra, dec, gal_b in REAL_STARS:
        pra, pdec = ms.healpix_nested_centre(12, sid >> ms.SOURCE_ID_HEALPIX_SHIFT)
        assert _sep_deg(ra, dec, pra, pdec) * 60.0 < 1.0  # a level-12 pixel is 0.86 arcmin across
        assert abs(ms.galactic_lb(ra, dec)[1] - gal_b) < 0.01
        for level in (3, 4, 7):
            pix = sid >> (ms.SOURCE_ID_HEALPIX_SHIFT + 2 * (12 - level))
            lo, hi = ms.source_id_range(level, pix)
            assert lo <= sid < hi
            cra, cdec = ms.healpix_nested_centre(level, pix)
            assert math.radians(_sep_deg(ra, dec, cra, cdec)) < ms.PIXEL_RADIUS_TIMES_NSIDE / (1 << level)


def test_pixel_ranges_tile_the_id_space_and_centres_cover_the_sphere() -> None:
    level = 3
    n = 12 * 4**level
    assert ms.source_id_range(level, 0)[0] == 0 and ms.source_id_range(level, n - 1)[1] == ms.SOURCE_ID_MAX
    assert all(ms.source_id_range(level, p)[1] == ms.source_id_range(level, p + 1)[0] for p in range(n - 1))
    centres = [ms.healpix_nested_centre(level, p) for p in range(n)]
    assert len({(round(a, 6), round(d, 6)) for a, d in centres}) == n
    # equal-area pixels, mirrored about the equator: the mean of sin(dec) over the centres is zero and the two
    # hemispheres hold the same number of centres (one ring of centres lies on the equator)
    assert abs(sum(math.sin(math.radians(d)) for _, d in centres)) < 1e-9
    north, south = (sum(1 for _, d in centres if d > 1e-9), sum(1 for _, d in centres if d < -1e-9))
    assert north == south and north + south == n - 4 * (1 << level)
    with pytest.raises(ValueError):
        ms.healpix_nested_centre(level, n)


def test_no_pixel_that_can_hold_a_region_star_is_skipped() -> None:
    """Every point of a fine grid that passes a region's Galactic cut lies in a kept pixel."""
    cfg = _cfg()
    level = ms.INDEX_START_LEVEL
    kept = {reg: {p for p in range(12 * 4**level) if ms.pixel_may_hold_region(reg, cfg, level, p)} for reg in ("halo", "bulge", "local")}
    assert len(kept["halo"]) < 12 * 4**level and len(kept["bulge"]) < len(kept["halo"])
    fine = 6
    c = cfg.live_ingestion.regions
    for p in range(12 * 4**fine):
        gl, gb = ms.galactic_lb(*ms.healpix_nested_centre(fine, p))
        parent = p >> (2 * (fine - level))
        if abs(gb) > float(c["halo"]["min_abs_b_deg"]):
            assert parent in kept["halo"]
        if abs(gb) > float(c["local"]["min_abs_b_deg"]):
            assert parent in kept["local"]
        if (min(gl, 360.0 - gl) <= float(c["bulge"]["gal_l_half_width_deg"])
                and float(c["bulge"]["abs_b_min_deg"]) <= abs(gb) <= float(c["bulge"]["abs_b_max_deg"])):
            assert parent in kept["bulge"]


def test_gaia_columns_are_the_ones_the_esa_query_selects() -> None:
    esa_cols = re.findall(r"\bg\.(\w+)", ls._select_columns_sql())
    assert list(ms.GAIA_COLUMNS) == esa_cols
    assert ESA not in ms.GAIA_MIRROR_URLS and ms.GAIA_MIRROR_URLS == [ARI, AIP]


# --------------------------------------------------------------------------------------------------------------
# A small sky served by a fake mirror and a fake IRSA


class _Resp:
    def __init__(self, status_code: int, body: Any, content_type: str = "application/json") -> None:
        self.status_code = status_code
        self.content = body if isinstance(body, bytes) else (body if isinstance(body, str) else json.dumps(body)).encode("utf-8")
        self.text = self.content.decode("utf-8")
        self.headers = {"Content-Type": content_type}

    def json(self) -> Any:
        return json.loads(self.content)


def _tap_json(rows: list[dict[str, Any]], cols: list[str]) -> dict[str, Any]:
    return {"metadata": [{"name": c} for c in cols], "data": [[r.get(c) for c in cols] for r in rows]}


def _sid_at(ra: float, dec: float, n: int) -> int:
    """A source_id in the level-12 pixel nearest to (ra, dec): found by search over the pixel's ancestors."""
    pix = 0
    best = min(range(12), key=lambda p: _sep_deg(ra, dec, *ms.healpix_nested_centre(0, p)))
    pix = best
    for level in range(1, 13):
        pix = min(range(4 * pix, 4 * pix + 4), key=lambda p: _sep_deg(ra, dec, *ms.healpix_nested_centre(level, p)))
    return (pix << ms.SOURCE_ID_HEALPIX_SHIFT) + n


class _Sky:
    """Stars with a Gaia row, cross-match rows and catalogue rows; `post` answers as the services did on 2026-11-26."""

    def __init__(self) -> None:
        self.stars: dict[int, dict[str, Any]] = {}
        self.calls: list[tuple[str, str]] = []
        self.slow_pixels: set[tuple[int, int]] = set()
        self.esa_up = False
        self.esa_busy = False

    def add(self, n: int, ra: float, dec: float, random_index: int, **over: Any) -> int:
        sid = _sid_at(ra, dec, n)
        gl, gb = ms.galactic_lb(ra, dec)
        star = {
            "gaia": {
                "source_id": sid, "ra": ra, "dec": dec, "l": gl, "b": gb, "parallax": 2.0, "parallax_error": 0.02,
                "parallax_over_error": 100.0, "pmra": over.get("pmra", 30.0), "pmdec": over.get("pmdec", -40.0),
                "ruwe": 1.0, "phot_g_mean_mag": 12.0 + n * 0.01, "phot_bp_mean_mag": 12.4, "phot_rp_mean_mag": 11.4,
                "teff_gspphot": 5200.0, "logg_gspphot": 4.5, "mh_gspphot": -1.2, "ebpminrp_gspphot": 0.02,
                "random_index": random_index,
            },
            "awn": {"source_id": sid, "original_ext_source_id": f"J{n:06d}.00+000000.0",
                    "number_of_neighbours": over.get("aw_nn", 1), "number_of_mates": 0},
            "tmn": {"source_id": sid, "original_ext_source_id": f"{n:08d}+0000000",
                    "number_of_neighbours": 1, "number_of_mates": over.get("tm_nm", 0)},
            "aw": {"designation": f"J{n:06d}.00+000000.0", "w1mpro": "10.100", "w1sigmpro": "0.023", "w2mpro": "10.150",
                   "w2sigmpro": "0.021", "w3mpro": "10.050", "w3sigmpro": over.get("w3sig", "0.060"), "w4mpro": "8.900",
                   "w4sigmpro": "", "cc_flags": "0000", "ext_flg": "0", "ph_qual": "AABU", "ra": f"{ra:.7f}", "dec": f"{dec:.7f}"},
            "tm": {"designation": f"{n:08d}+0000000", "j_m": 10.9, "j_msigcom": 0.022, "h_m": 10.5, "h_msigcom": 0.021,
                   "k_m": 10.4, "k_msigcom": over.get("ksig", 0.019), "ph_qual": "AAA"},
            "in_cone": over.get("in_cone", True),
            "in_psc": over.get("in_psc", True),
        }
        self.stars[sid] = star
        return sid

    def post(self, url: str, data: dict[str, Any] | None = None, timeout: int = 15, files: Any = None) -> _Resp:
        q = (data or {}).get("QUERY", "")
        self.calls.append((url, q))
        if url == ESA:
            if self.esa_busy:
                return _Resp(429, "<html><body>SERVICE ERROR - 429: maximum number of jobs allowed per user in the queue (50)</body></html>", "text/html")
            if not self.esa_up:
                return _Resp(200, "<html><body>Preparing for Gaia DR4</body></html>", "text/html; charset=UTF-8")
            raise AssertionError("the ESA answers of these tests are given per test")
        if url == AIP:
            return _Resp(400, "<VOTABLE>statement timeout</VOTABLE>", "application/xml")
        if url == ARI:
            if "gaiadr1." in q:
                return _Resp(400, "<VOTABLE>unresolved identifiers: allwise_original_valid</VOTABLE>", "application/xml")
            rng = re.search(r"g\.source_id >= (\d+) AND g\.source_id < (\d+)", q)
            if rng:
                lo, hi = int(rng.group(1)), int(rng.group(2))
                for (level, pix) in self.slow_pixels:
                    if ms.source_id_range(level, pix) == (lo, hi):
                        raise requests.exceptions.ReadTimeout("patch too slow")
                rows = [s["gaia"] for sid, s in self.stars.items() if lo <= sid < hi]
                return _Resp(200, _tap_json(rows, ["source_id", "random_index"]))
            if "SELECT g.source_id, g.random_index FROM gaiadr3.gaia_source AS g WHERE" in q:
                raise requests.exceptions.ReadTimeout("whole-region scan")
            ids = [int(x) for x in re.search(r"source_id IN \(([\d,]+)\)", q).group(1).split(",")]  # type: ignore[union-attr]
            xcols = ["source_id", "original_ext_source_id", "number_of_neighbours", "number_of_mates"]
            if "allwise_best_neighbour" in q:
                return _Resp(200, _tap_json([self.stars[i]["awn"] for i in ids if i in self.stars], xcols))
            if "tmass_psc_xsc_best_neighbour" in q:
                return _Resp(200, _tap_json([self.stars[i]["tmn"] for i in ids if i in self.stars], xcols))
            return _Resp(200, _tap_json([self.stars[i]["gaia"] for i in ids if i in self.stars], list(ms.GAIA_COLUMNS)))
        assert url == ls.IRSA_TAP_URL
        if files is not None:
            xml = files["up"][1]
            sids = [int(x) for x in re.findall(r"<TR><TD>(\d+)</TD>", xml)]
            cols = ["sid"] + [c.strip() for c in ms._ALLWISE_COLS.split(",")]
            lines = [",".join(cols)]
            for sid in sids:
                s = self.stars[sid]
                if s["in_cone"]:
                    lines.append(",".join([str(sid)] + [str(s["aw"][c]) for c in cols[1:]]))
                    # a neighbour in the same cone, under another name: it must not be taken for the star
                    lines.append(",".join([str(sid), "J999999.99+999999.9"] + ["9.999"] * (len(cols) - 2)))
            return _Resp(200, "\n".join(lines) + "\n", "text/csv")
        names = re.findall(r"'([^']+)'", q)
        if ms.TMASS_TABLE in q:
            rows = [s["tm"] for s in self.stars.values() if s["tm"]["designation"] in names and s["in_psc"]]
            return _Resp(200, _tap_json(rows, ["designation", "j_m", "j_msigcom", "h_m", "h_msigcom", "k_m", "k_msigcom", "ph_qual"]))
        rows = [s["aw"] for s in self.stars.values() if s["aw"]["designation"] in names]
        return _Resp(200, _tap_json(rows, [c.strip() for c in ms._ALLWISE_COLS.split(",")]))


@pytest.fixture()
def sky(monkeypatch: Any) -> _Sky:
    s = _Sky()
    monkeypatch.setattr(requests, "post", s.post)
    monkeypatch.setattr(ls, "_tap_endpoint_failures", {})
    return s


def test_joined_rows_apply_the_cuts_of_the_esa_join(tmp_path: Path, sky: _Sky) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    good = sky.add(1, 150.0, 60.0, 500)
    far = sky.add(2, 151.0, 61.0, 300, in_cone=False)          # AllWISE source outside the cone: asked by name
    two_wise = sky.add(3, 152.0, 62.0, 100, aw_nn=2)            # two AllWISE neighbours
    mate = sky.add(4, 153.0, 63.0, 200, tm_nm=1)                # a 2MASS mate
    no_w3 = sky.add(5, 154.0, 64.0, 400, w3sig="")              # W3 not measured
    no_k = sky.add(6, 155.0, 65.0, 600, ksig=None)              # Ks uncertainty missing
    xsc_only = sky.add(7, 156.0, 66.0, 700, in_psc=False)       # no point-source row
    unknown = 123456789

    rows, mans = ms.joined_rows_from_mirror([good, far, two_wise, mate, no_w3, no_k, xsc_only, unknown], cfg, cache)
    assert [r["source_id"] for r in rows] == [far, good]  # sorted by random_index
    assert all(u != ESA for u, _ in sky.calls)
    r = rows[1]
    # the keys and names the ESA query returns
    wanted = set(re.findall(r"\bg\.(\w+)", ls._select_columns_sql())) | {
        "wise_designation", "w1mpro", "w1mpro_error", "w2mpro", "w2mpro_error", "w3mpro", "w3mpro_error", "w4mpro",
        "w4mpro_error", "cc_flags", "ext_flag", "ph_qual", "wise_ra", "wise_dec", "allwise_n_neighbours",
        "j_m", "j_msigcom", "h_m", "h_msigcom", "ks_m", "ks_msigcom", "tmass_ph_qual",
    }
    assert set(r) == wanted
    assert r["wise_designation"] == "J000001.00+000000.0" and r["cc_flags"] == "0000" and r["ext_flag"] == 0
    assert r["w1mpro"] == 10.1 and r["w3mpro_error"] == 0.06 and r["w4mpro_error"] is None and r["ks_m"] == 10.4
    assert r["tmass_ph_qual"] == "AAA" and r["ph_qual"] == "AABU" and r["allwise_n_neighbours"] == 1
    star = ls._row_to_star_dict(r, gaia_release="dr3")
    assert star["mags"]["W1"] == 10.1 and star["mags"]["Ks"] == 10.4

    archives = {(m.archive, m.release) for m in mans}
    assert {("gaia", "dr3_mirror_source"), ("gaia", "dr3_mirror_allwise_bn"), ("gaia", "dr3_mirror_tmass_bn"),
            ("allwise", "allwise_upload"), ("allwise", "allwise"), ("2mass", "fp_psc")} <= archives
    # the cone was laid at the Gaia position moved back to the AllWISE epoch
    up = next(m for m in mans if m.release == "allwise_upload")
    assert "TAP_UPLOAD.up: 5 positions" in up.query_text

    # a second call reads the stored answers
    n = len(sky.calls)
    rows2, _ = ms.joined_rows_from_mirror([good, far, two_wise, mate, no_w3, no_k, xsc_only, unknown], cfg, cache)
    assert rows2 == rows and len(sky.calls) == n
    assert ms.joined_rows_from_mirror([], cfg, cache) == ([], [])


def test_upload_positions_are_at_the_allwise_epoch() -> None:
    xml = ms._upload_votable([(7, 10.0, -5.0)])
    assert "<TR><TD>7</TD><TD>10.00000000</TD><TD>-5.00000000</TD></TR>" in xml
    assert ms.ALLWISE_EPOCH_YR < ms.GAIA_DR3_EPOCH_YR
    with pytest.raises(ValueError):
        ms._in_list(["J1'; DROP"], quote=True)


def test_index_is_read_in_sky_patches_and_stored_as_the_one_query_index(tmp_path: Path, sky: _Sky) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    a = sky.add(1, 150.0, 60.0, 30)     # high northern latitude
    b = sky.add(2, 20.0, -70.0, 10)     # high southern latitude
    c = sky.add(3, 200.0, 25.0, 20)     # b about +85
    sid_plane = sky.add(4, 266.4, -29.0, 5)  # the Galactic centre: its pixel is never asked for the halo
    level = ms.INDEX_START_LEVEL
    slow = a >> (ms.SOURCE_ID_HEALPIX_SHIFT + 2 * (12 - level))
    sky.slow_pixels.add((level, slow))  # this patch times out once and is read as its four children

    where = ls._region_where_sql("halo", cfg)
    idx_query = " ".join(f"SELECT g.source_id, g.random_index FROM gaiadr3.gaia_source AS g WHERE {where}".split())
    sig = ls._tap_signature(ls.GAIA_TAP_URLS, idx_query)
    index, stored, patches = ms.region_index_from_mirror(
        where_gaia=where, reg="halo", cfg=cfg, cache=cache, store_as_signature=sig, store_query_text=idx_query, workers=2,
    )
    assert index == [{"source_id": b, "random_index": 10}, {"source_id": c, "random_index": 20}, {"source_id": a, "random_index": 30}]
    assert sid_plane not in {r["source_id"] for r in index}
    kept = sum(ms.pixel_may_hold_region("halo", cfg, level, p) for p in range(12 * 4**level))
    assert len(patches) == kept - 1 + 4
    assert stored is not None and stored.row_count == 3 and "assembled from" in stored.query_text and idx_query in stored.query_text

    # the stored list answers the pipeline's own index query without a request
    n = len(sky.calls)
    rows, man, hit = ls._tap_query_cached(urls=ls.GAIA_TAP_URLS, query=idx_query, archive="gaia", release="dr3_halo_index", cache=cache)
    assert hit is True and rows == index and man.sha256 == stored.sha256 and len(sky.calls) == n


def test_a_patch_that_keeps_failing_is_an_error_not_an_empty_patch(tmp_path: Path, sky: _Sky, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    monkeypatch.setattr(ms, "INDEX_MAX_LEVEL", ms.INDEX_START_LEVEL + 1)
    a = sky.add(1, 150.0, 60.0, 30)
    level = ms.INDEX_START_LEVEL
    pix = a >> (ms.SOURCE_ID_HEALPIX_SHIFT + 2 * (12 - level))
    sky.slow_pixels.update({(level, pix), *((level + 1, ch) for ch in range(4 * pix, 4 * pix + 4))})
    with pytest.raises(ArchiveAccessError):
        ms._index_patch(ls._region_where_sql("halo", cfg), "halo", level, pix, cfg, cache, 5)

    # an answer as long as the service's row limit may be cut short: it is split, and refused at the last level
    monkeypatch.setattr(ms, "MIRROR_ROW_GUARD", 1)
    sky.slow_pixels.clear()
    with pytest.raises(ArchiveAccessError, match="cut short"):
        ms._index_patch(ls._region_where_sql("halo", cfg), "halo", level, pix, cfg, cache, 5)


def test_the_halo_sample_is_built_while_esa_is_closed(tmp_path: Path, sky: _Sky) -> None:
    """End to end through the pipeline's own entry point: ESA serves its downtime page, the mirrors lack the
    AllWISE/2MASS tables and time out on the whole-region list, and the sample still comes out, in random_index
    order, after the cursor."""
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    ids = [sky.add(i, 100.0 + 7.0 * i, 40.0 + 2.0 * i, 1000 - 10 * i) for i in range(1, 9)]
    sky.add(20, 110.0, 50.0, 955, aw_nn=3)  # in the index, dropped by the cross-match cut
    stars, mans = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="halo", after_random_index=940)
    got = [int(s["source_id"]) for s in stars]
    assert got == [ids[4], ids[3], ids[2], ids[1], ids[0]]  # random_index 950, 960, ... 990
    assert stars[0]["mags"]["W1"] == 10.1
    assert any(m.release == "dr3_halo_index" and "assembled from" in m.query_text for m in mans)

    # the second channel of a run builds the same sample from stored answers alone
    n = len(sky.calls)
    again, _ = ls.fetch_live_halo_bulge_sample(cfg, cache, limit=10, region="halo", after_random_index=940)
    assert [s["source_id"] for s in again] == [s["source_id"] for s in stars]
    assert all(u == ESA or "gaiadr1." in q for u, q in sky.calls[n:])  # only the ESA join is retried, nothing else


def test_single_star_falls_back_to_the_mirror_route(tmp_path: Path, sky: _Sky, monkeypatch: Any) -> None:
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    sid = sky.add(1, 150.0, 60.0, 30)
    monkeypatch.setattr(ls, "enrich_star_live_for_vetting", lambda star, cfg, cache: (star, []))
    star, mans = ls.fetch_single_star_live(f"Gaia DR3 {sid}", cfg, cache)
    assert star["source_id"] == str(sid) and star["mags"]["J"] == 10.9 and len(mans) >= 5
    with pytest.raises(ArchiveAccessError, match="not found"):
        ls.fetch_single_star_live("424242", cfg, cache)


def test_a_busy_esa_queue_is_not_waited_for_when_the_mirror_route_exists(tmp_path: Path, sky: _Sky, monkeypatch: Any) -> None:
    """On 2026-12-02 (Gaia DR4 opened) ESA answered HTTP 429 "maximum number of jobs in the queue" for hours. The
    single-star fetch and the sample join waited the full busy schedule (about thirteen minutes) before taking the
    mirror route, for every star."""
    cfg = _cfg()
    cache = RawCache(tmp_path / "raw", max_cache_gb=1.0)
    sky.esa_busy = True
    slept: list[float] = []
    monkeypatch.setattr(ls.time, "sleep", lambda s: slept.append(s))
    monkeypatch.setattr(ls, "enrich_star_live_for_vetting", lambda star, cfg, cache: (star, []))
    sid = sky.add(1, 150.0, 60.0, 30)
    star, _ = ls.fetch_single_star_live(str(sid), cfg, cache)
    assert star["source_id"] == str(sid) and not [s for s in slept if s >= min(ls.TAP_BUSY_WAITS_S)]
    assert sum(1 for u, _ in sky.calls if u == ESA) == 1  # asked once, not once per wait

