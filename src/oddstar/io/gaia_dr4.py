"""Gaia DR4 for the live pipeline: its tables and columns, its epoch, its link to DR3, and its bulk files.

Gaia DR4 opened on 2026-12-02. This module is everything that differs from DR3; the rest of the pipeline reads a
star the same way under both releases. `gaia.release: "dr3"` does not enter this module, and its query texts (and
with them the raw-cache signatures of every stored DR3 answer) are unchanged.

What differs, read from the real catalogue on 2026-12-02/03 (`gaiadr4` in the ESA TAP table list, and the Parquet
files of region 400, 744,764 sources around Gaia DR3 2313527259757898240):

- **Epoch.** DR4 positions are at 2017.5; DR3's are at 2016.0. The pipeline keeps one convention: a star's
  `ra_deg`/`dec_deg` are at 2016.0 (`PIPELINE_EPOCH_YR`), which is what every later step moves them from. A DR4
  row is moved back 1.5 years with its own proper motion when it is read (`to_pipeline_row`), and the catalogue
  position is kept beside it. A cone search in the DR4 tables is centred on the star's place at 2017.5.
- **Stellar parameters.** `gaia_source` has no `teff_gspphot`, `logg_gspphot`, `mh_gspphot`, `ebpminrp_gspphot`.
  It has `teff`, `logg`, `mh`, `ebpminrp`, with `ap_origin` and `extinction_origin` naming the table they come
  from (`ap_xp` for 99.5% of the sources that have them in region 400; also `ap_rvs`, `ap_hot`, `vari_rrlyrae`).
  The row carries them under the DR3 names the row code reads, and the star records the origin.
- **Binary and radial-velocity data.** `non_single_star` is in `all_source_flags`; `rv_amplitude_robust` and
  `rv_chisq_pvalue` are in `all_source_rvs`, where `rv_method_used` is called `rv_single_method_used`. DR3 gave an
  amplitude only for bright stars. DR4 gives one for faint stars too, and for them it is noise: in region 400
  every one of the 33,721 stars measured with method 2 that has an amplitude has one above 5 km/s (median 196
  km/s). `meta_row` therefore passes the amplitude on only for method 1, as DR3 did by construction.
- **AllWISE and 2MASS.** DR4 has no cross-match tables to them yet. The star's DR3 number is read from
  `dr3_neighbourhood` (the row with `probable_match`; there is exactly one for 97.6% of DR4 sources in region
  400, and none for the rest) and the DR3 cross-match tables are asked with that number. A DR4 source without a
  probable DR3 match has no AllWISE/2MASS row and is absent from a sample, as a DR3 star without a match is.
- **Numbers.** 97.0% of the probable matches of region 400 keep their DR3 number in DR4; 3.0% do not. A star's
  `source_id` under this release is its DR4 number and `gaia_dr3_source_id` is its DR3 number.

**The bulk files.** On the day DR4 opened the ESA archive answered every query with HTTP 429 and both mirrors
failed. The catalogue is also published as Parquet files on ESA's download server (`BULK_BASE_URL`), one folder per
table, split into HEALPix regions and sorted by `source_id`. A file is read by HTTP range requests: the footer
(two requests), then the columns asked for of the row groups that can hold the stars asked for. One star costs
about 50 MB and two seconds. Every by-number read here asks a TAP service first and reads the bulk files when no
service answers; the manifest says which.
"""

from __future__ import annotations

import hashlib
import io
import json
import math
import re
import threading
import time
from typing import Any, Callable

import requests

from oddstar.config import PipelineConfig
from oddstar.errors import ArchiveAccessError
from oddstar.io.cache import RawCache
from oddstar.io.physics import angular_separation_arcsec, propagate_position
from oddstar.schemas import ManifestRecord

RELEASE = "dr4"
SCHEMA = "gaiadr4"
REF_EPOCH_YR = 2017.5
# The epoch of every position the pipeline holds (Gaia DR3's). DR4 rows are moved to it when they are read.
PIPELINE_EPOCH_YR = 2016.0

# gaia_source columns, under the names the pipeline's row code reads (the DR3 names) -> the DR4 column
SOURCE_COLUMNS: dict[str, str] = {
    "source_id": "source_id", "ra": "ra", "dec": "dec", "l": "l", "b": "b",
    "parallax": "parallax", "parallax_error": "parallax_error", "parallax_over_error": "parallax_over_error",
    "pmra": "pmra", "pmdec": "pmdec", "ruwe": "ruwe",
    "phot_g_mean_mag": "phot_g_mean_mag", "phot_bp_mean_mag": "phot_bp_mean_mag", "phot_rp_mean_mag": "phot_rp_mean_mag",
    "teff_gspphot": "teff", "logg_gspphot": "logg", "mh_gspphot": "mh", "ebpminrp_gspphot": "ebpminrp",
    "random_index": "random_index",
}
# DR4 columns kept beside them under their own names
SOURCE_EXTRA_COLUMNS = ("ref_epoch", "ap_origin", "extinction_origin", "phot_variable_flag", "phot_variable_best_class",
                        "unreliable_astrometry")
SOURCE_DR4_COLUMNS = tuple(dict.fromkeys([*SOURCE_COLUMNS.values(), *SOURCE_EXTRA_COLUMNS]))

# A cone in the DR4 tables is laid at the star's 2017.5 position and is this much wider than asked; the rows are
# then moved to 2016.0 and cut at the radius asked. 1.5 years at 1.3 arcsec per year.
CONE_PAD_ARCSEC = 2.0

BULK_BASE_URL = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
BULK_FOLDERS: dict[str, str] = {
    "gaia_source": "GaiaSource",
    "dr3_neighbourhood": "Cross_match/Dr3Neighbourhood",
    "all_source_flags": "All-source/AllSourceFlags",
    "all_source_rvs": "All-source/AllSourceRvs",
}
BULK_USER_AGENT = "oddstar-pipeline"
BULK_TIMEOUT_S = 300
# The first character of a region name is the HEALPix base pixel (0 to 11), the rest are base-4 digits of the
# nested pixel inside it: region "400" is base pixel 4, level-2 pixel 00.
FACE_CHARS = "0123456789AB"
SOURCE_ID_HEALPIX_LEVEL = 12
SOURCE_ID_HEALPIX_SHIFT = 35
# No point of a HEALPix pixel is further than this from its centre (radians, times nside); see mirror_sample
PIXEL_RADIUS_TIMES_NSIDE = 1.25
# A cone read skips the row groups whose run of source numbers covers no pixel of this level near the cone
CONE_PRUNE_LEVEL = 6
# Tables of the last row groups read, so the two cones of one star do not download the same columns twice
_ROW_GROUP_MEMO: dict[tuple[str, int, tuple[str, ...]], Any] = {}
_ROW_GROUP_MEMO_MAX = 6
_ROW_GROUP_MEMO_LOCK = threading.Lock()  # a region is read by several threads (gaia_dr4_region)


def is_dr4(cfg: PipelineConfig | Any) -> bool:
    return str(getattr(getattr(cfg, "gaia", None), "release", "")).lower() == RELEASE


def designation(source_id: Any) -> str:
    return f"Gaia DR4 {source_id}"


def region_where(where_dr3: str) -> str:
    """The region cut of `live_survey._region_where_sql` with DR4's column names."""
    return where_dr3.replace("g.teff_gspphot", "g.teff").replace("g.mh_gspphot", "g.mh")


def index_query(where_dr3: str) -> str:
    return " ".join(f"SELECT g.source_id, g.random_index FROM {SCHEMA}.gaia_source AS g WHERE {region_where(where_dr3)}".split())


def _truthy(v: Any) -> bool:
    if isinstance(v, str):
        return v.strip().lower() in {"true", "t", "1", "yes"}
    return bool(v) and not (isinstance(v, float) and math.isnan(v))


def _num(v: Any) -> float | None:
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def to_pipeline_row(raw: dict[str, Any]) -> dict[str, Any]:
    """A DR4 `gaia_source` row under the pipeline's column names, with its position moved to 2016.0.

    `ra`/`dec` of the result are at `PIPELINE_EPOCH_YR`; `ra_dr4`/`dec_dr4` are the catalogue values at `ref_epoch`.
    A row without proper motion is not moved (the catalogue has no 2016.0 position for it either).
    """
    row: dict[str, Any] = {name: raw.get(col) for name, col in SOURCE_COLUMNS.items()}
    for col in SOURCE_EXTRA_COLUMNS:
        if col in raw:
            row[col] = raw[col]
    ra, dec = _num(raw.get("ra")), _num(raw.get("dec"))
    epoch = _num(raw.get("ref_epoch")) or REF_EPOCH_YR
    row["ref_epoch"] = epoch
    row["ra_dr4"], row["dec_dr4"] = ra, dec
    pmra, pmdec = _num(raw.get("pmra")), _num(raw.get("pmdec"))
    if ra is not None and dec is not None and pmra is not None and pmdec is not None:
        row["ra"], row["dec"] = propagate_position(ra, dec, pmra, pmdec, epoch, PIPELINE_EPOCH_YR)
    return row


def position_at_dr4_epoch(ra: float, dec: float, pmra: float | None, pmdec: float | None) -> tuple[float, float]:
    """Where a star with this 2016.0 position is in the DR4 tables (2017.5)."""
    return propagate_position(ra, dec, float(pmra or 0.0), float(pmdec or 0.0), PIPELINE_EPOCH_YR, REF_EPOCH_YR)


# --------------------------------------------------------------------------------------------------------------
# Bulk files


def region_path(source_id: int) -> str:
    """Base pixel character and the twelve base-4 digits of the level-12 nested HEALPix pixel in a source number."""
    pix = int(source_id) >> SOURCE_ID_HEALPIX_SHIFT
    face, rest = divmod(pix, 4**SOURCE_ID_HEALPIX_LEVEL)
    if not 0 <= face < 12:
        raise ValueError(f"source_id {source_id} is outside the HEALPix numbering")
    digits = ""
    for _ in range(SOURCE_ID_HEALPIX_LEVEL):
        digits = str(rest % 4) + digits
        rest //= 4
    return FACE_CHARS[face] + digits


def region_pixel(region: str) -> tuple[int, int]:
    """(level, nested pixel) of a region name."""
    level = len(region) - 1
    pix = FACE_CHARS.index(region[0])
    for ch in region[1:]:
        pix = 4 * pix + int(ch)
    return level, pix


class _RangeFile(io.RawIOBase):
    """A read-only file over HTTP range requests (what `pyarrow.parquet` needs to read parts of a remote file)."""

    def __init__(self, url: str) -> None:
        super().__init__()
        self.url = url
        self.pos = 0
        self.n_requests = 0
        self.n_bytes = 0
        self._session = requests.Session()
        self._session.headers["User-Agent"] = BULK_USER_AGENT
        head = self._session.head(url, timeout=60, allow_redirects=True)
        if head.status_code != 200 or "Content-Length" not in head.headers:
            raise ArchiveAccessError(f"Gaia bulk file {url}: HTTP {head.status_code}", retryable=True)
        self.size = int(head.headers["Content-Length"])

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = 0) -> int:
        self.pos = offset if whence == 0 else self.pos + offset if whence == 1 else self.size + offset
        return self.pos

    def read(self, n: int = -1) -> bytes:
        if n is None or n < 0:
            n = self.size - self.pos
        if n == 0 or self.pos >= self.size:
            return b""
        end = min(self.size, self.pos + n) - 1
        resp = self._session.get(self.url, headers={"Range": f"bytes={self.pos}-{end}"}, timeout=BULK_TIMEOUT_S)
        if resp.status_code not in (200, 206):
            raise ArchiveAccessError(f"Gaia bulk file {self.url}: HTTP {resp.status_code} on a range request", retryable=True)
        data = resp.content if resp.status_code == 206 else resp.content[self.pos:end + 1]
        self.n_requests += 1
        self.n_bytes += len(data)
        self.pos += len(data)
        return data

    def readinto(self, b: Any) -> int:
        data = self.read(len(b))
        b[: len(data)] = data
        return len(data)


def _open_parquet(url: str) -> Any:
    """A `pyarrow.parquet.ParquetFile` over a bulk file. Tests replace this with a reader of local files."""
    try:
        import pyarrow.parquet as pq
    except ImportError as exc:  # pragma: no cover - the dependency is in requirements.lock
        raise ArchiveAccessError("Reading the Gaia DR4 bulk files needs pyarrow (pip install 'oddstar[gaia_bulk]')",
                                 retryable=False) from exc
    try:
        return pq.ParquetFile(_RangeFile(url), pre_buffer=True)
    except ArchiveAccessError:
        raise
    except Exception as exc:
        raise ArchiveAccessError(f"Gaia bulk file {url}: {type(exc).__name__}: {exc}", retryable=True) from exc


def _fetch_text(url: str) -> str:
    """A small text file of the download server. Tests replace this."""
    try:
        resp = requests.get(url, headers={"User-Agent": BULK_USER_AGENT}, timeout=120)
    except requests.exceptions.RequestException as exc:
        raise ArchiveAccessError(f"Gaia bulk file list {url}: {type(exc).__name__}: {exc}", retryable=True) from exc
    if resp.status_code != 200:
        raise ArchiveAccessError(f"Gaia bulk file list {url}: HTTP {resp.status_code}", retryable=True)
    return resp.text


def bulk_files(table: str, cache: RawCache) -> tuple[dict[str, list[str]], ManifestRecord]:
    """{region name: [file urls]} of a bulk table, from its `_data_file_sizes.txt` (stored once)."""
    folder = BULK_FOLDERS[table]
    url = f"{BULK_BASE_URL}{folder}/_data_file_sizes.txt"
    sig = hashlib.sha256(url.encode("utf-8")).hexdigest()[:24]
    release = f"{RELEASE}_bulk_files_{table}"
    cached = cache.lookup("gaia", release, sig)
    if cached is not None and not cached.offline_fixture:
        text, man = cache.read_bytes(cached).decode("utf-8"), cached
    else:
        text = _fetch_text(url)
        man = cache.put(archive="gaia", release=release, request_signature=sig, query_text=url,
                        payload=text.encode("utf-8"), row_count=len(text.splitlines()), offline_fixture=False)
    out: dict[str, list[str]] = {}
    for line in text.splitlines():
        m = re.search(r"(data/region=([0-9AB]+)/\S+\.parquet)", line)
        if m:
            out.setdefault(m.group(2), []).append(f"{BULK_BASE_URL}{folder}/{m.group(1)}")
    if not out:
        raise ArchiveAccessError(f"Gaia bulk file list {url} names no region file", retryable=False)
    for urls in out.values():
        urls.sort()
    return out, man


def _region_of(path: str, regions: dict[str, list[str]]) -> str | None:
    for n in range(2, len(path) + 1):
        if path[:n] in regions:
            return path[:n]
    return None


def _read_row_group(pf: Any, url: str, group: int, columns: tuple[str, ...]) -> Any:
    key = (url, group, columns)
    with _ROW_GROUP_MEMO_LOCK:
        if key in _ROW_GROUP_MEMO:
            return _ROW_GROUP_MEMO[key]
    try:
        tb = pf.read_row_group(group, columns=list(columns))
    except ArchiveAccessError:
        raise
    except Exception as exc:
        raise ArchiveAccessError(f"Gaia bulk file {url}: {type(exc).__name__}: {exc}", retryable=True) from exc
    with _ROW_GROUP_MEMO_LOCK:
        while len(_ROW_GROUP_MEMO) >= _ROW_GROUP_MEMO_MAX:
            _ROW_GROUP_MEMO.pop(next(iter(_ROW_GROUP_MEMO)))
        _ROW_GROUP_MEMO[key] = tb
    return tb


def _clean(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    for r in rows:
        for k, v in r.items():
            if isinstance(v, float) and not math.isfinite(v):
                r[k] = None
    return rows


def _bulk_cached(table: str, request: dict[str, Any], cache: RawCache,
                 read: Callable[[], tuple[list[dict[str, Any]], list[str]]]) -> tuple[list[dict[str, Any]], ManifestRecord]:
    """Rows of a bulk read, stored in the raw cache under the request that produced them."""
    text = json.dumps({"bulk": BULK_BASE_URL, "table": table, **request}, sort_keys=True)
    sig = hashlib.sha256(text.encode("utf-8")).hexdigest()[:24]
    release = f"{RELEASE}_bulk_{table}"
    cached = cache.lookup("gaia", release, sig)
    if cached is not None and not cached.offline_fixture:
        return json.loads(cache.read_bytes(cached).decode("utf-8")), cached
    rows, files = read()
    man = cache.put(archive="gaia", release=release, request_signature=sig,
                    query_text=f"{text} [read from {len(files)} file(s): {', '.join(f.rsplit('/', 1)[-1] for f in files)}]",
                    payload=json.dumps(rows, sort_keys=True).encode("utf-8"), row_count=len(rows), offline_fixture=False)
    return rows, man


def bulk_rows_by_id(table: str, ids: list[int], columns: tuple[str, ...], cache: RawCache, *,
                    id_column: str = "source_id") -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """The rows of a bulk table whose `id_column` is one of `ids`.

    The files are sorted by `source_id`, so for that column only the row groups whose range holds a number asked
    for are read. `dr3_source_id` (in `dr3_neighbourhood`) is looked for in the whole region file of the number
    asked: a star is in the same patch of sky under both releases unless it sits on the edge of a region.
    """
    want = sorted({int(i) for i in ids})
    if not want:
        return [], []
    regions, files_man = bulk_files(table, cache)
    cols = tuple(dict.fromkeys([id_column, *columns]))

    def read() -> tuple[list[dict[str, Any]], list[str]]:
        import pyarrow as pa
        import pyarrow.compute as pc

        by_region: dict[str, list[int]] = {}
        for sid in want:
            reg = _region_of(region_path(sid), regions)
            if reg is not None:
                by_region.setdefault(reg, []).append(sid)
        rows: list[dict[str, Any]] = []
        used: list[str] = []
        for reg, sids in sorted(by_region.items()):
            for url in regions[reg]:
                pf = _open_parquet(url)
                md = pf.metadata
                idx = pf.schema_arrow.names.index("source_id")
                for g in range(md.num_row_groups):
                    if id_column == "source_id":
                        st = md.row_group(g).column(idx).statistics
                        if st is not None and st.has_min_max and not any(st.min <= s <= st.max for s in sids):
                            continue
                    tb = _read_row_group(pf, url, g, cols)
                    hit = tb.filter(pc.is_in(tb[id_column], value_set=pa.array(sids, type=tb[id_column].type)))
                    if hit.num_rows:
                        rows.extend(hit.to_pylist())
                    if url not in used:
                        used.append(url)
        rows.sort(key=lambda r: (int(r[id_column]), int(r.get("source_id") or 0)))
        return _clean(rows), used

    rows, man = _bulk_cached(table, {"columns": list(cols), "id_column": id_column, "ids": want}, cache, read)
    return rows, [files_man, man]


def _regions_near(ra: float, dec: float, radius_deg: float, regions: dict[str, list[str]]) -> list[str]:
    """Regions that can hold a point within `radius_deg` of a position (a superset: by pixel centre and size)."""
    from oddstar.io.mirror_sample import healpix_nested_centre

    out = []
    for reg in regions:
        level, pix = region_pixel(reg)
        c_ra, c_dec = healpix_nested_centre(level, pix)
        reach = radius_deg + math.degrees(PIXEL_RADIUS_TIMES_NSIDE / (1 << level))
        if angular_separation_arcsec(ra, dec, c_ra, c_dec) / 3600.0 <= reach:
            out.append(reg)
    return sorted(out)


def _id_range_near(lo: int, hi: int, ra: float, dec: float, radius_deg: float) -> bool:
    """False only when no source numbered `lo` to `hi` can lie within `radius_deg` of the position.

    A source number names its HEALPix pixel, and a run of numbers is a run of pixels: the pixels of level
    `CONE_PRUNE_LEVEL` that the run covers are tested by centre and size.
    """
    from oddstar.io.mirror_sample import healpix_nested_centre

    shift = SOURCE_ID_HEALPIX_SHIFT + 2 * (SOURCE_ID_HEALPIX_LEVEL - CONE_PRUNE_LEVEL)
    reach = radius_deg + math.degrees(PIXEL_RADIUS_TIMES_NSIDE / (1 << CONE_PRUNE_LEVEL))
    return any(
        angular_separation_arcsec(ra, dec, *healpix_nested_centre(CONE_PRUNE_LEVEL, pix)) / 3600.0 <= reach
        for pix in range(int(lo) >> shift, (int(hi) >> shift) + 1)
    )


def bulk_cone(ra: float, dec: float, radius_deg: float, columns: tuple[str, ...], cache: RawCache,
              ) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """`gaia_source` rows within `radius_deg` of a position at the DR4 epoch, from the bulk files."""
    regions, files_man = bulk_files("gaia_source", cache)
    cols = tuple(dict.fromkeys(["source_id", "ra", "dec", *columns]))

    def read() -> tuple[list[dict[str, Any]], list[str]]:
        import numpy as np
        import pyarrow as pa

        rows: list[dict[str, Any]] = []
        used: list[str] = []
        ra0, dec0 = math.radians(ra), math.radians(dec)
        for reg in _regions_near(ra, dec, radius_deg, regions):
            for url in regions[reg]:
                pf = _open_parquet(url)
                id_col = pf.schema_arrow.names.index("source_id")
                for g in range(pf.metadata.num_row_groups):
                    # the file is sorted by source_id: a row group is a run of sky pixels
                    st = pf.metadata.row_group(g).column(id_col).statistics
                    if st is not None and st.has_min_max and not _id_range_near(st.min, st.max, ra, dec, radius_deg):
                        continue
                    tb = _read_row_group(pf, url, g, cols)
                    t_ra = np.radians(tb["ra"].to_numpy(zero_copy_only=False).astype(float))
                    t_dec = np.radians(tb["dec"].to_numpy(zero_copy_only=False).astype(float))
                    # haversine separation
                    h = np.sin((t_dec - dec0) / 2.0) ** 2 + math.cos(dec0) * np.cos(t_dec) * np.sin((t_ra - ra0) / 2.0) ** 2
                    sep_deg = np.degrees(2.0 * np.arcsin(np.sqrt(np.clip(h, 0.0, 1.0))))
                    near = np.flatnonzero(sep_deg <= radius_deg)
                    if len(near):
                        rows.extend(tb.take(pa.array(near)).to_pylist())
                    used.append(url)
        rows.sort(key=lambda r: int(r["source_id"]))
        return _clean(rows), used

    rows, man = _bulk_cached("gaia_source", {"columns": list(cols), "cone": [round(ra, 7), round(dec, 7), round(radius_deg, 7)]},
                             cache, read)
    return rows, [files_man, man]


# --------------------------------------------------------------------------------------------------------------
# A TAP service first, the bulk files when none answers


# After this many TAP rounds in a row with no answer, the services are not asked again for a while in this process:
# on 2026-12-02 one mirror took over a minute to refuse each query. A stored answer is still used.
TAP_GIVE_UP_AFTER = 1
TAP_GIVE_UP_FOR_S = 900.0
_TAP_STATE = {"failures": 0, "skip_until": 0.0}


def _tap(query: str, release: str, cache: RawCache, *, timeout_s: int = 60, sleep: Any = None,
         ) -> tuple[list[dict[str, Any]], ManifestRecord]:
    from oddstar.io import live_survey as ls

    text = " ".join(query.split())
    if time.monotonic() < _TAP_STATE["skip_until"]:
        cached = cache.lookup("gaia", release, ls._tap_signature(ls.GAIA_TAP_URLS, text))
        if cached is None or cached.offline_fixture:
            raise ArchiveAccessError("Gaia TAP services gave no answer a moment ago; not asked again yet", retryable=True)
    try:
        # No wait on a busy queue: the bulk files give the same rows
        rows, man, _ = ls._tap_query_cached(urls=ls.GAIA_TAP_URLS, query=text, archive="gaia", release=release,
                                            cache=cache, timeout_s=timeout_s, busy_waits_s=(), sleep=sleep)
    except ArchiveAccessError:
        _TAP_STATE["failures"] += 1
        if _TAP_STATE["failures"] >= TAP_GIVE_UP_AFTER:
            _TAP_STATE["skip_until"] = time.monotonic() + TAP_GIVE_UP_FOR_S
        raise
    _TAP_STATE["failures"] = 0
    return rows, man


def _in_list(values: list[int]) -> str:
    return ", ".join(str(int(v)) for v in values)


def source_rows(ids: list[Any], cfg: PipelineConfig, cache: RawCache, *, chunk: int = 500, sleep: Any = None,
                ) -> tuple[dict[int, dict[str, Any]], list[ManifestRecord]]:
    """{DR4 number: pipeline row} of `gaia_source` (see `to_pipeline_row`)."""
    from oddstar.io import gaia_dr4_region

    want = sorted({int(i) for i in ids})
    out: dict[int, dict[str, Any]] = {}
    # A star of a region catalogue already stored (the same table, read from the release files) is not asked for
    stored, mans = gaia_dr4_region.stored_records(want, cfg, cache)
    for sid, rec in stored.items():
        out[sid] = to_pipeline_row(rec["source"])
    want = [i for i in want if i not in out]
    for i in range(0, len(want), chunk):
        part = want[i : i + chunk]
        try:
            rows, man = _tap(f"SELECT {', '.join(SOURCE_DR4_COLUMNS)} FROM {SCHEMA}.gaia_source WHERE source_id IN ({_in_list(part)})",
                             f"{RELEASE}_source", cache, sleep=sleep)
            mans.append(man)
        except ArchiveAccessError:
            rows, b_mans = bulk_rows_by_id("gaia_source", part, SOURCE_DR4_COLUMNS, cache)
            mans.extend(b_mans)
        for r in rows:
            out[int(r["source_id"])] = to_pipeline_row(r)
    return out, mans


def _links(column: str, ids: list[Any], cache: RawCache, chunk: int, sleep: Any,
           ) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    want = sorted({int(i) for i in ids})
    cols = ("source_id", "dr3_source_id", "angular_distance", "magnitude_difference", "probable_match")
    rows_all: list[dict[str, Any]] = []
    mans: list[ManifestRecord] = []
    for i in range(0, len(want), chunk):
        part = want[i : i + chunk]
        try:
            rows, man = _tap(f"SELECT {', '.join(cols)} FROM {SCHEMA}.dr3_neighbourhood WHERE {column} IN ({_in_list(part)})",
                             f"{RELEASE}_dr3_neighbourhood", cache, sleep=sleep)
            mans.append(man)
        except ArchiveAccessError:
            rows, b_mans = bulk_rows_by_id("dr3_neighbourhood", part, cols, cache, id_column=column)
            mans.extend(b_mans)
        rows_all.extend(r for r in rows if _truthy(r.get("probable_match")))
    return rows_all, mans


def dr3_ids(dr4_ids: list[Any], cfg: PipelineConfig, cache: RawCache, *, chunk: int = 500, sleep: Any = None,
            ) -> tuple[dict[int, int], list[ManifestRecord]]:
    """{DR4 number: DR3 number} for the DR4 sources that have a probable DR3 match (`dr3_neighbourhood`)."""
    from oddstar.io import gaia_dr4_region

    want = sorted({int(i) for i in dr4_ids})
    stored, s_mans = gaia_dr4_region.stored_records(want, cfg, cache)
    out = {sid: int(rec["dr3_source_id"]) for sid, rec in stored.items() if rec.get("dr3_source_id") is not None}
    rows, mans = _links("source_id", [i for i in want if i not in stored], cache, chunk, sleep)
    best: dict[int, dict[str, Any]] = {}
    for r in rows:
        sid = int(r["source_id"])
        if sid not in best or (_num(r.get("angular_distance")) or 1e9) < (_num(best[sid].get("angular_distance")) or 1e9):
            best[sid] = r
    out.update({sid: int(r["dr3_source_id"]) for sid, r in best.items()})
    return out, [*s_mans, *mans]


def dr4_ids(dr3_source_ids: list[Any], cfg: PipelineConfig, cache: RawCache, *, chunk: int = 500, sleep: Any = None,
            ) -> tuple[dict[int, int], list[ManifestRecord]]:
    """{DR3 number: DR4 number} for the DR3 sources a DR4 source names as its probable match."""
    rows, mans = _links("dr3_source_id", dr3_source_ids, cache, chunk, sleep)
    best: dict[int, dict[str, Any]] = {}
    for r in rows:
        d3 = int(r["dr3_source_id"])
        if d3 not in best or (_num(r.get("angular_distance")) or 1e9) < (_num(best[d3].get("angular_distance")) or 1e9):
            best[d3] = r
    return {d3: int(r["source_id"]) for d3, r in best.items()}, mans


def meta_row(source_id: Any, cfg: PipelineConfig, cache: RawCache, *, sleep: Any = None,
             ) -> tuple[dict[str, Any] | None, list[ManifestRecord]]:
    """Binary, radial-velocity and variability data of a DR4 source under the DR3 names the vetting fetch reads.

    `rv_amplitude_robust` is passed on only when the velocity was measured with method 1 (see the module text).
    None when `gaia_source` has no such source.
    """
    sid = int(source_id)
    src_cols = ("radial_velocity_error", "rv_nb_transits", "phot_variable_flag", "phot_variable_best_class")
    rvs_cols = ("rv_single_method_used", "rv_chisq_pvalue", "rv_amplitude_robust")
    try:
        rows, man = _tap(
            f"""SELECT g.source_id, {', '.join('g.' + c for c in src_cols)}, f.non_single_star, {', '.join('r.' + c for c in rvs_cols)}
                FROM {SCHEMA}.gaia_source AS g
                LEFT JOIN {SCHEMA}.all_source_flags AS f ON g.source_id = f.source_id
                LEFT JOIN {SCHEMA}.all_source_rvs AS r ON g.source_id = r.source_id
                WHERE g.source_id = {sid}""", f"{RELEASE}_meta", cache, timeout_s=30, sleep=sleep)
        mans = [man]
        raw = dict(rows[0]) if rows else None
    except ArchiveAccessError:
        src, m1 = bulk_rows_by_id("gaia_source", [sid], src_cols, cache)
        flags, m2 = bulk_rows_by_id("all_source_flags", [sid], ("non_single_star",), cache)
        rvs, m3 = bulk_rows_by_id("all_source_rvs", [sid], rvs_cols, cache)
        mans = [*m1, *m2, *m3]
        raw = {**src[0], **(flags[0] if flags else {}), **(rvs[0] if rvs else {})} if src else None
    if raw is None:
        return None, mans
    method = raw.get("rv_single_method_used")
    amp = _num(raw.get("rv_amplitude_robust"))
    return {
        "non_single_star": raw.get("non_single_star"),
        "radial_velocity_error": raw.get("radial_velocity_error"),
        "rv_nb_transits": raw.get("rv_nb_transits"),
        "rv_method_used": method,
        "rv_chisq_pvalue": raw.get("rv_chisq_pvalue"),
        "rv_amplitude_robust": amp if (method is not None and int(method) == 1) else None,
        "rv_amplitude_robust_dr4": amp,
        "phot_variable_flag": raw.get("phot_variable_flag"),
        "phot_variable_best_class": raw.get("phot_variable_best_class"),
    }, mans


def cone_rows(ra: float, dec: float, radius_arcsec: float, columns: tuple[str, ...], cfg: PipelineConfig, cache: RawCache, *,
              pmra: float | None = None, pmdec: float | None = None, where: str = "", release_label: str = RELEASE,
              timeout_s: int = 30, sleep: Any = None, row_cap: int | None = None,
              ) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """`gaia_source` rows within `radius_arcsec` of a 2016.0 position, with their own positions moved to 2016.0.

    `ra`, `dec`, `pmra`, `pmdec` are the target's (2016.0). The DR4 tables are asked around the target's 2017.5
    place, `CONE_PAD_ARCSEC` wider, and each row is moved back with its own proper motion before the cut at the
    radius asked. `where` is a further condition on the bare DR4 column names (TAP only: with it the bulk files are
    not read). An answer of `row_cap` rows or more is refused as possibly cut short.
    """
    c_ra, c_dec = position_at_dr4_epoch(ra, dec, pmra, pmdec)
    wide = (radius_arcsec + CONE_PAD_ARCSEC) / 3600.0
    cols = tuple(dict.fromkeys(["source_id", "ra", "dec", "pmra", "pmdec", "ref_epoch", *columns]))
    query = (f"SELECT {', '.join(cols)} FROM {SCHEMA}.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
             f"CIRCLE('ICRS', {c_ra:.6f}, {c_dec:.6f}, {wide:.6f}))" + (f" AND {where}" if where else ""))
    try:
        rows, man = _tap(query, release_label, cache, timeout_s=timeout_s, sleep=sleep)
        mans = [man]
    except ArchiveAccessError:
        if where:
            raise
        rows, mans = bulk_cone(c_ra, c_dec, wide, cols, cache)
    if row_cap is not None and len(rows) >= row_cap:
        raise ArchiveAccessError(f"The Gaia DR4 list for a cone of {wide:g} deg came back at the archive's row limit ({row_cap}): "
                                 "it is not the whole cone", retryable=False)
    out = []
    for r in rows:
        r_ra, r_dec = _num(r.get("ra")), _num(r.get("dec"))
        if r_ra is None or r_dec is None:
            continue
        row = dict(r)
        row["ra_dr4"], row["dec_dr4"] = r_ra, r_dec
        p_ra, p_dec = _num(r.get("pmra")), _num(r.get("pmdec"))
        if p_ra is not None and p_dec is not None:
            row["ra"], row["dec"] = propagate_position(r_ra, r_dec, p_ra, p_dec, _num(r.get("ref_epoch")) or REF_EPOCH_YR, PIPELINE_EPOCH_YR)
        if angular_separation_arcsec(ra, dec, float(row["ra"]), float(row["dec"])) <= radius_arcsec:
            out.append(row)
    return out, mans


# --------------------------------------------------------------------------------------------------------------
# The sample rows: Gaia DR4, the DR3 cross-match through the star's DR3 number, AllWISE and 2MASS at IRSA


def joined_rows(source_ids: list[Any], cfg: PipelineConfig, cache: RawCache,
                ) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """The joined Gaia x AllWISE x 2MASS rows of these DR4 sources, with the cuts of the sample join.

    The same columns as `mirror_sample.joined_rows_from_mirror` returns under DR3, plus `dr3_source_id` and the DR4
    columns of `to_pipeline_row`. A source without a probable DR3 match, or whose DR3 match fails a cross-match
    cut, is absent.
    """
    from oddstar.io import mirror_sample as ms

    ids = sorted({int(s) for s in source_ids})
    if not ids:
        return [], []
    gaia, mans = source_rows(ids, cfg, cache)
    links, l_mans = dr3_ids(list(gaia), cfg, cache)
    mans.extend(l_mans)
    linked = {sid: links[sid] for sid in gaia if sid in links}
    awn3, tmn3, bn_mans = ms.dr3_best_neighbours(sorted(set(linked.values())), cache, cfg)
    mans.extend(bn_mans)
    awn = {sid: awn3[d3] for sid, d3 in linked.items() if d3 in awn3}
    tmn = {sid: tmn3[d3] for sid, d3 in linked.items() if d3 in tmn3}
    for sid, d3 in linked.items():
        gaia[sid]["dr3_source_id"] = d3
    rows, j_mans = ms.join_catalogue_rows(ids, gaia, awn, tmn, cfg, cache)
    mans.extend(j_mans)
    return rows, mans
