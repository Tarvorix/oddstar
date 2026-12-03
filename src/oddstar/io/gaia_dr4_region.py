"""The stars of a live region under Gaia DR4, read from ESA's download server when no Gaia TAP service answers.

A live sample starts from the list of every star of a region (halo, bulge, local) and then needs, for each star,
its `gaia_source` row, its DR3 number and the rows of Gaia DR3's AllWISE and 2MASS best-neighbour tables. A TAP
service gives all of that; on the days after DR4 opened (2026-12-02) none answered. The same tables are published
as files:

- `Gaia/gdr4/GaiaSource/` and `Gaia/gdr4/Cross_match/Dr3Neighbourhood/`: Parquet, read by HTTP range requests
  (`oddstar.io.gaia_dr4`).
- `Gaia/gedr3/cross_match/allwise_best_neighbour/` and `.../tmasspscxsc_best_neighbour/`: gzip CSV, the tables
  `gaiadr3.allwise_best_neighbour` and `gaiadr3.tmass_psc_xsc_best_neighbour` (the DR3 cross-match is the EDR3
  one). They are sorted by the other catalogue's number, so every file is read through once and only the rows of
  the region's stars are kept; each file's MD5 is checked against the server's list.

`region_catalogue` reads the region once and stores one record per star: the DR4 row, the DR3 number of its probable
match, and the two best-neighbour rows. The cross-match rule is Gaia's own, as under DR3: nothing is matched by
position here. For the halo cut this is 628 GaiaSource files (about 34 GB of the columns read), the link table of
the same sky and 19 GB of cross-match files. Every file read is stored as a piece, so an interrupted build goes on
where it stopped.

The region cut is applied here by `region_mask`, which must select what the SQL of `live_survey._region_where_sql`
selects (`tests/test_gaia_dr4_region.py` evaluates both on the same rows). A comparison with a missing value is
false, as in SQL.

A stored catalogue is a stored copy of the release: `gaia_dr4.source_rows`, `gaia_dr4.dr3_ids`,
`mirror_sample.dr3_best_neighbours` and the region index read it before they ask a service. A star outside every
stored catalogue is asked for as before.
"""

from __future__ import annotations

import hashlib
import io
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Any, Callable

import requests

from oddstar.config import PipelineConfig
from oddstar.errors import ArchiveAccessError
from oddstar.io import gaia_dr4 as g4
from oddstar.io.cache import RawCache
from oddstar.schemas import ManifestRecord

CATALOGUE_VERSION = 1
DR3_XMATCH_BASE_URL = "https://cdn.gea.esac.esa.int/Gaia/gedr3/cross_match/"
DR3_XMATCH_FOLDERS: dict[str, str] = {"allwise": "allwise_best_neighbour", "tmass": "tmasspscxsc_best_neighbour"}
# The columns `mirror_sample._best_neighbour_queries` asks the TAP tables for
XMATCH_COLUMNS = ("source_id", "original_ext_source_id", "number_of_neighbours", "number_of_mates")
LINK_COLUMNS = ("source_id", "dr3_source_id", "angular_distance", "magnitude_difference", "probable_match")
# Columns the cut of each region reads (DR4 names)
CUT_COLUMNS: dict[str, tuple[str, ...]] = {
    "halo": ("parallax_over_error", "parallax", "ruwe", "b", "phot_g_mean_mag", "teff", "mh", "pmra", "pmdec"),
    "bulge": ("l", "b", "parallax", "parallax_over_error", "ruwe", "phot_g_mean_mag", "teff"),
    "local": ("parallax_over_error", "parallax", "ruwe", "b", "phot_g_mean_mag", "teff", "pmra", "pmdec"),
}
SOURCE_WORKERS = 6
XMATCH_WORKERS = 4
FILE_ATTEMPTS = 4
FILE_RETRY_WAIT_S = 10.0
STREAM_TIMEOUT_S = (60, 300)
CSV_BLOCK_BYTES = 16 * 1024 * 1024

_MEMO: dict[str, tuple[dict[int, dict[str, Any]], ManifestRecord]] = {}
_MEMO_LOCK = threading.Lock()

Progress = Callable[[str], None]


def _where_text(reg: str, cfg: PipelineConfig) -> str:
    """The region cut as the SQL a TAP service would be given (DR4 column names): what a stored piece is a piece of."""
    from oddstar.io import live_survey as ls

    return " ".join(g4.region_where(ls._region_where_sql(reg, cfg)).split())


def region_mask(reg: str, cfg: PipelineConfig, cols: dict[str, Any]) -> Any:
    """Boolean array: the rows that pass the cut of `live_survey._region_where_sql(reg, cfg)`.

    `cols` holds the DR4 columns of `CUT_COLUMNS[reg]` as arrays, missing values as NaN.
    """
    import numpy as np

    c = {k: float(v) for k, v in cfg.live_ingestion.regions[reg].items()}
    v = {name: np.asarray(cols[name], dtype=float) for name in CUT_COLUMNS[reg]}
    with np.errstate(invalid="ignore", divide="ignore"):
        if reg == "bulge":
            return ((v["l"] <= c["gal_l_half_width_deg"]) | (v["l"] >= 360.0 - c["gal_l_half_width_deg"])) \
                & (np.abs(v["b"]) >= c["abs_b_min_deg"]) & (np.abs(v["b"]) <= c["abs_b_max_deg"]) \
                & (v["parallax"] >= c["parallax_min_mas"]) & (v["parallax"] <= c["parallax_max_mas"]) \
                & (v["parallax_over_error"] > c["min_parallax_over_error"]) \
                & (v["ruwe"] < c["max_ruwe"]) \
                & (v["phot_g_mean_mag"] >= c["g_mag_min"]) & (v["phot_g_mean_mag"] <= c["g_mag_max"]) \
                & (v["teff"] >= c["teff_min_k"]) & (v["teff"] <= c["teff_max_k"])
        vtan = 4.74047 * np.sqrt(v["pmra"] * v["pmra"] + v["pmdec"] * v["pmdec"]) / v["parallax"]
        mask = (v["parallax_over_error"] > c["min_parallax_over_error"]) \
            & (v["parallax"] >= c["parallax_min_mas"]) & (v["parallax"] <= c["parallax_max_mas"]) \
            & (v["ruwe"] < c["max_ruwe"]) \
            & (np.abs(v["b"]) > c["min_abs_b_deg"]) \
            & (v["phot_g_mean_mag"] >= c["g_mag_min"]) & (v["phot_g_mean_mag"] <= c["g_mag_max"]) \
            & (v["teff"] >= c["teff_min_k"]) & (v["teff"] <= c["teff_max_k"]) \
            & (vtan > c["min_vtan_kms"])
        if reg == "halo":
            mask = mask & (v["mh"] < c["max_mh_gspphot"])
        return mask


# --------------------------------------------------------------------------------------------------------------
# Stored pieces


def _stored(release: str, request: dict[str, Any], cache: RawCache, build: Callable[[], tuple[Any, int, str]] | None,
            ) -> tuple[Any, ManifestRecord] | None:
    """The stored answer of `request`, built and stored when absent (None when absent and `build` is None)."""
    text = json.dumps(request, sort_keys=True)
    sig = hashlib.sha256(text.encode("utf-8")).hexdigest()[:24]
    cached = cache.lookup("gaia", release, sig)
    if cached is not None and not cached.offline_fixture:
        return json.loads(cache.read_bytes(cached).decode("utf-8")), cached
    if build is None:
        return None
    data, n_rows, note = build()
    man = cache.put(archive="gaia", release=release, request_signature=sig, query_text=f"{text} {note}".strip(),
                    payload=json.dumps(data, sort_keys=True).encode("utf-8"), row_count=n_rows, offline_fixture=False)
    return data, man


def _with_retries(what: str, fn: Callable[[], Any], sleep: Callable[[float], None]) -> Any:
    last: BaseException | None = None
    for attempt in range(FILE_ATTEMPTS):
        try:
            return fn()
        except ArchiveAccessError as exc:
            if not exc.retryable:
                raise
            last = exc
        except (requests.exceptions.RequestException, OSError) as exc:
            last = exc
        if attempt + 1 < FILE_ATTEMPTS:
            sleep(FILE_RETRY_WAIT_S * (attempt + 1))
    raise ArchiveAccessError(f"{what}: no complete read in {FILE_ATTEMPTS} attempts ({type(last).__name__}: {last})", retryable=True)


def _in_parallel(items: list[Any], fn: Callable[[Any], Any], workers: int, progress: Progress | None, label: str) -> list[Any]:
    done = 0
    lock = threading.Lock()
    t0 = time.monotonic()

    def run(item: Any) -> Any:
        nonlocal done
        out = fn(item)
        with lock:
            done += 1
            if progress is not None and (done % 20 == 0 or done == len(items)):
                progress(f"{label}: {done} of {len(items)} files ({time.monotonic() - t0:.0f} s)")
        return out

    if workers <= 1 or len(items) <= 1:
        return [run(i) for i in items]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(run, items))


# --------------------------------------------------------------------------------------------------------------
# 1. The gaia_source rows of the region


def _source_file_rows(url: str, reg: str, cfg: PipelineConfig) -> list[dict[str, Any]]:
    import numpy as np
    import pyarrow as pa

    pf = g4._open_parquet(url)
    rows: list[dict[str, Any]] = []
    for group in range(pf.metadata.num_row_groups):
        try:
            tb = pf.read_row_group(group, columns=list(g4.SOURCE_DR4_COLUMNS))
        except ArchiveAccessError:
            raise
        except Exception as exc:
            raise ArchiveAccessError(f"Gaia bulk file {url}: {type(exc).__name__}: {exc}", retryable=True) from exc
        mask = region_mask(reg, cfg, {n: tb[n].to_numpy(zero_copy_only=False) for n in CUT_COLUMNS[reg]})
        hit = np.flatnonzero(mask)
        if len(hit):
            rows.extend(tb.take(pa.array(hit)).to_pylist())
    rows.sort(key=lambda r: int(r["source_id"]))
    return g4._clean(rows)


def _region_source_rows(reg: str, cfg: PipelineConfig, cache: RawCache, workers: int, progress: Progress | None,
                        sleep: Callable[[float], None]) -> tuple[dict[int, dict[str, Any]], int]:
    from oddstar.io import mirror_sample as ms

    regions, _ = g4.bulk_files("gaia_source", cache)
    urls = [u for name in sorted(regions) if ms.pixel_may_hold_region(reg, cfg, *g4.region_pixel(name)) for u in regions[name]]
    where = _where_text(reg, cfg)

    def piece(url: str) -> list[dict[str, Any]]:
        rel = url[len(g4.BULK_BASE_URL):]
        request = {"bulk": g4.BULK_BASE_URL, "file": rel, "region": reg, "where": where, "columns": list(g4.SOURCE_DR4_COLUMNS)}

        def build() -> tuple[Any, int, str]:
            rows = _with_retries(f"Gaia bulk file {rel}", lambda: _source_file_rows(url, reg, cfg), sleep)
            return rows, len(rows), "[every row group read; the cut applied by gaia_dr4_region.region_mask]"

        got = _stored(f"{g4.RELEASE}_bulk_region_{reg}_source_file", request, cache, build)
        assert got is not None
        return got[0]

    out: dict[int, dict[str, Any]] = {}
    for rows in _in_parallel(urls, piece, workers, progress, f"Gaia DR4 {reg} star list"):
        for r in rows:
            out[int(r["source_id"])] = r
    return out, len(urls)


# --------------------------------------------------------------------------------------------------------------
# 2. The DR3 number of each star


def _region_links(ids: list[int], cache: RawCache, workers: int, progress: Progress | None,
                  sleep: Callable[[float], None]) -> dict[int, int]:
    regions, _ = g4.bulk_files("dr3_neighbourhood", cache)
    by_region: dict[str, list[int]] = {}
    for sid in ids:
        name = g4._region_of(g4.region_path(sid), regions)
        if name is not None:
            by_region.setdefault(name, []).append(sid)

    def piece(name: str) -> list[dict[str, Any]]:
        return _with_retries(f"Gaia DR4 dr3_neighbourhood region {name}",
                             lambda: g4.bulk_rows_by_id("dr3_neighbourhood", by_region[name], LINK_COLUMNS, cache)[0], sleep)

    best: dict[int, dict[str, Any]] = {}
    for rows in _in_parallel(sorted(by_region), piece, workers, progress, "Gaia DR4 link to DR3"):
        for r in rows:
            if not g4._truthy(r.get("probable_match")):
                continue
            sid = int(r["source_id"])
            if sid not in best or (g4._num(r.get("angular_distance")) or 1e9) < (g4._num(best[sid].get("angular_distance")) or 1e9):
                best[sid] = r
    return {sid: int(r["dr3_source_id"]) for sid, r in best.items()}


# --------------------------------------------------------------------------------------------------------------
# 3. Gaia DR3's AllWISE and 2MASS best-neighbour rows of those DR3 numbers


class _Md5Stream(io.RawIOBase):
    """A stream that keeps the MD5 and the length of what was read through it."""

    def __init__(self, raw: Any) -> None:
        super().__init__()
        self._raw = raw
        self.md5 = hashlib.md5()  # noqa: S324 - the server lists MD5 sums; this is a transfer check
        self.n_bytes = 0

    def readable(self) -> bool:
        return True

    def readinto(self, b: Any) -> int:
        data = self._raw.read(len(b))
        if not data:
            return 0
        b[: len(data)] = data
        self.md5.update(data)
        self.n_bytes += len(data)
        return len(data)


def _open_stream(url: str) -> Any:
    """The bytes of a file of the download server as a stream. Tests replace this with a reader of local files."""
    resp = requests.get(url, headers={"User-Agent": g4.BULK_USER_AGENT}, stream=True, timeout=STREAM_TIMEOUT_S)
    if resp.status_code != 200:
        resp.close()
        raise ArchiveAccessError(f"Gaia cross-match file {url}: HTTP {resp.status_code}", retryable=True)
    resp.raw.decode_content = False
    return resp.raw


def _xmatch_file_rows(url: str, md5_listed: str, id_array: Any) -> list[dict[str, Any]]:
    """The rows of one gzip CSV best-neighbour file whose `source_id` is in `id_array` (a pyarrow int64 array)."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.csv as pacsv

    raw = _open_stream(url)
    stream = _Md5Stream(raw)
    rows: list[dict[str, Any]] = []
    try:
        reader = pacsv.open_csv(
            pa.CompressedInputStream(pa.PythonFile(stream, mode="r"), "gzip"),
            read_options=pacsv.ReadOptions(block_size=CSV_BLOCK_BYTES),
            convert_options=pacsv.ConvertOptions(
                include_columns=list(XMATCH_COLUMNS),
                column_types={"source_id": pa.int64(), "original_ext_source_id": pa.string(),
                              "number_of_neighbours": pa.int32(), "number_of_mates": pa.int32()},
            ),
        )
        for batch in reader:
            hit = batch.filter(pc.is_in(batch.column("source_id"), value_set=id_array))
            if hit.num_rows:
                rows.extend(hit.to_pylist())
        while stream.readinto(bytearray(1 << 20)):  # anything after the last CSV block still counts for the MD5
            pass
    except ArchiveAccessError:
        raise
    except Exception as exc:
        raise ArchiveAccessError(f"Gaia cross-match file {url}: {type(exc).__name__}: {exc}", retryable=True) from exc
    finally:
        close = getattr(raw, "close", None)
        if close is not None:
            close()
    if stream.md5.hexdigest() != md5_listed:
        raise ArchiveAccessError(f"Gaia cross-match file {url}: MD5 {stream.md5.hexdigest()} of the {stream.n_bytes} bytes read "
                                 f"is not the listed {md5_listed}", retryable=True)
    rows.sort(key=lambda r: int(r["source_id"]))
    return rows


def _xmatch_files(table: str, cache: RawCache) -> list[tuple[str, str]]:
    """[(url, md5)] of a DR3 best-neighbour table, from the folder's `_MD5SUM.txt` (stored once)."""
    folder = DR3_XMATCH_FOLDERS[table]
    url = f"{DR3_XMATCH_BASE_URL}{folder}/_MD5SUM.txt"

    def build() -> tuple[Any, int, str]:
        text = g4._fetch_text(url)
        return text, len(text.splitlines()), ""

    got = _stored("dr3_bulk_xmatch_files", {"list": url}, cache, build)
    assert got is not None
    files = []
    for line in str(got[0]).splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].endswith(".csv.gz"):
            files.append((f"{DR3_XMATCH_BASE_URL}{folder}/{parts[1]}", parts[0]))
    if not files:
        raise ArchiveAccessError(f"Gaia cross-match file list {url} names no data file", retryable=False)
    return sorted(files)


def _region_best_neighbours(table: str, dr3_ids: list[int], cache: RawCache, workers: int, progress: Progress | None,
                            sleep: Callable[[float], None]) -> dict[int, dict[str, Any]]:
    import pyarrow as pa

    ids = sorted(set(dr3_ids))
    ids_sha = hashlib.sha256(",".join(map(str, ids)).encode("utf-8")).hexdigest()
    id_array = pa.array(ids, type=pa.int64())

    def piece(item: tuple[str, str]) -> list[dict[str, Any]]:
        url, md5 = item
        rel = url[len(DR3_XMATCH_BASE_URL):]
        request = {"bulk": DR3_XMATCH_BASE_URL, "file": rel, "md5": md5, "columns": list(XMATCH_COLUMNS),
                   "source_ids_sha256": ids_sha, "n_source_ids": len(ids)}

        def build() -> tuple[Any, int, str]:
            rows = _with_retries(f"Gaia cross-match file {rel}", lambda: _xmatch_file_rows(url, md5, id_array), sleep)
            return rows, len(rows), "[the whole file read and its MD5 checked; rows of the listed source_ids kept]"

        got = _stored(f"dr3_bulk_{table}_bn_file", request, cache, build)
        assert got is not None
        return got[0]

    out: dict[int, dict[str, Any]] = {}
    for rows in _in_parallel(_xmatch_files(table, cache), piece, workers, progress, f"Gaia DR3 {table} best neighbours"):
        for r in rows:
            out[int(r["source_id"])] = r
    return out


# --------------------------------------------------------------------------------------------------------------
# The catalogue of a region


def _request(reg: str, cfg: PipelineConfig) -> dict[str, Any]:
    return {"bulk": g4.BULK_BASE_URL, "dr3_cross_match": DR3_XMATCH_BASE_URL, "region": reg, "where": _where_text(reg, cfg),
            "columns": list(g4.SOURCE_DR4_COLUMNS), "catalogue_version": CATALOGUE_VERSION}


def region_catalogue(reg: str, cfg: PipelineConfig, cache: RawCache, *, build: bool = True, progress: Progress | None = None,
                     source_workers: int = SOURCE_WORKERS, xmatch_workers: int = XMATCH_WORKERS,
                     sleep: Callable[[float], None] | None = None,
                     ) -> tuple[dict[int, dict[str, Any]], ManifestRecord] | None:
    """{DR4 number: record} of every star of the region, and the manifest of the stored catalogue.

    A record is `{"source": the gaia_source row (DR4 columns, DR4 epoch), "dr3_source_id": the probable DR3 match or
    None, "allwise_bn": Gaia DR3's AllWISE best-neighbour row of that DR3 number or None, "tmass_bn": the same for
    2MASS}`. With `build=False` a catalogue that is not stored gives None and nothing is read.
    """
    request = _request(reg, cfg)
    key = f"{cache.raw_dir.resolve()} {json.dumps(request, sort_keys=True)}"
    with _MEMO_LOCK:
        if key in _MEMO:
            return _MEMO[key]
    do_sleep = sleep if sleep is not None else time.sleep

    def assemble() -> tuple[Any, int, str]:
        sources, n_files = _region_source_rows(reg, cfg, cache, source_workers, progress, do_sleep)
        ids = sorted(sources)
        links = _region_links(ids, cache, source_workers, progress, do_sleep)
        dr3 = sorted(set(links.values()))
        awn = _region_best_neighbours("allwise", dr3, cache, xmatch_workers, progress, do_sleep) if dr3 else {}
        tmn = _region_best_neighbours("tmass", dr3, cache, xmatch_workers, progress, do_sleep) if dr3 else {}
        records = [{"source": sources[sid], "dr3_source_id": links.get(sid), "allwise_bn": awn.get(links.get(sid, -1)),
                    "tmass_bn": tmn.get(links.get(sid, -1))} for sid in ids]
        note = (f"[{len(ids)} sources from {n_files} GaiaSource files; {len(links)} with a probable DR3 match "
                f"(dr3_neighbourhood); {len(awn)} with an AllWISE and {len(tmn)} with a 2MASS best-neighbour row of Gaia DR3]")
        return records, len(records), note

    got = _stored(f"{g4.RELEASE}_bulk_region_{reg}", request, cache, assemble if build else None)
    if got is None:
        return None
    out = ({int(rec["source"]["source_id"]): rec for rec in got[0]}, got[1])
    with _MEMO_LOCK:
        _MEMO[key] = out
    return out


def region_index(reg: str, cfg: PipelineConfig, cache: RawCache, *, build: bool = True, progress: Progress | None = None,
                 ) -> tuple[list[dict[str, int]], ManifestRecord] | None:
    """Every star of the region as {source_id, random_index}, sorted by random_index: what the index query returns."""
    got = region_catalogue(reg, cfg, cache, build=build, progress=progress)
    if got is None:
        return None
    index = [{"source_id": sid, "random_index": int(rec["source"]["random_index"])} for sid, rec in got[0].items()]
    index.sort(key=lambda r: r["random_index"])
    return index, got[1]


def stored_records(ids: list[int], cfg: PipelineConfig, cache: RawCache) -> tuple[dict[int, dict[str, Any]], list[ManifestRecord]]:
    """The records of these DR4 numbers in the catalogues already stored (no region is read for this)."""
    out: dict[int, dict[str, Any]] = {}
    mans: list[ManifestRecord] = []
    want = {int(i) for i in ids}
    for reg in cfg.live_ingestion.regions:
        if not want - set(out):
            break
        got = region_catalogue(reg, cfg, cache, build=False)
        if got is None:
            continue
        found = {sid: got[0][sid] for sid in want if sid in got[0] and sid not in out}
        if found:
            out.update(found)
            mans.append(got[1])
    return out, mans


def stored_best_neighbours(dr3_ids: list[int], cfg: PipelineConfig, cache: RawCache,
                           ) -> tuple[dict[int, dict[str, Any] | None], dict[int, dict[str, Any] | None], list[ManifestRecord]]:
    """({DR3 number: AllWISE row or None}, {DR3 number: 2MASS row or None}, manifests) from the stored catalogues.

    A DR3 number is a key only when a stored catalogue holds a star with that probable match; None then means the
    DR3 table has no row for it.
    """
    want = {int(i) for i in dr3_ids}
    awn: dict[int, dict[str, Any] | None] = {}
    tmn: dict[int, dict[str, Any] | None] = {}
    mans: list[ManifestRecord] = []
    for reg in cfg.live_ingestion.regions:
        if not want - set(awn):
            break
        got = region_catalogue(reg, cfg, cache, build=False)
        if got is None:
            continue
        used = False
        for rec in got[0].values():
            d3 = rec.get("dr3_source_id")
            if d3 is not None and int(d3) in want and int(d3) not in awn:
                awn[int(d3)], tmn[int(d3)] = rec.get("allwise_bn"), rec.get("tmass_bn")
                used = True
        if used:
            mans.append(got[1])
    return awn, tmn, mans
