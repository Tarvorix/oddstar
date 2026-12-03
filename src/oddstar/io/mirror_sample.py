"""The Gaia x AllWISE x 2MASS sample without the ESA Gaia archive.

The live sample is a join of Gaia DR3 with the AllWISE and 2MASS catalogues. ESA is the only service that holds all of
it: its copies `gaiadr1.allwise_original_valid` and `gaiadr1.tmass_original_valid` are on no mirror. When ESA is closed
(2026-11-25 to 2026-12-02 for the DR4 deployment, when this was written) no sample could be built at all.

This module reads the same stars and the same values from services that stay up:

- **Gaia DR3 mirror** (ARI Heidelberg, then AIP Potsdam): `gaia_source` and the two cross-match tables
  `allwise_best_neighbour` and `tmass_psc_xsc_best_neighbour`, each by `source_id`. These are primary-key lookups and
  take about a second for a few hundred stars.
- **IRSA**: the AllWISE Source Catalog row of each star, found by position (a TAP upload cone) and accepted only when
  its designation is the one Gaia's cross-match names; and the 2MASS Point Source Catalog row, by designation.

The cuts are the ones `live_survey._phot_quality_where_sql` writes in SQL, applied here to the rows.

Checked on 2026-11-26 against the first 1,000 halo stars, which ESA had served earlier: asked for those 1,000 ids,
this route returned all 1,000. For the 25 of them with a stored ESA-route record, every Gaia, AllWISE and 2MASS value
agreed except three 2MASS uncertainties (of 75), each 0.001 mag smaller here (0.049 against 0.050, 0.024 against
0.025, 0.025 against 0.026): IRSA's `j_msigcom`/`k_msigcom` and ESA's copy differ in the last digit for a few
sources. A run made through this route is therefore not guaranteed to repeat to the last digit through ESA; the
manifests of the run name the services that answered (`2mass`, `allwise_upload`, `*_mirror_*`).

Two differences from the ESA query, both measured on the mirror on 2026-11-26:

- The 2MASS designation comes from `tmass_psc_xsc_best_neighbour.original_ext_source_id`. ESA's query reads it from
  `tmass_psc_xsc_join.original_psc_source_id`; a lookup in that table by `clean_tmass_psc_xsc_oid` did not finish in
  120 s on the mirror. A cross-match to an extended-source entry with no point-source designation finds no row in
  the point source catalogue either way, and the star is dropped, as the ESA join drops it.
- The list of all stars of a region (the "index") is read in patches of sky. The mirror answers a `source_id` range
  at about 100,000 table rows per second (the table is stored in that order) and did not finish a `random_index`
  range of a million rows in 200 s. `source_id` holds the HEALPix level-12 pixel of the star in its high bits, so a
  range of ids is a pixel of a coarser level, and pixels that lie wholly outside the region are not asked.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
from concurrent.futures import ThreadPoolExecutor
from typing import Any

import requests

from oddstar.config import PipelineConfig
from oddstar.errors import ArchiveAccessError
from oddstar.io import live_survey as ls
from oddstar.io.cache import RawCache
from oddstar.schemas import ManifestRecord

# Mirrors of Gaia DR3 that hold gaiadr3.* (the ESA archive is not asked here: this route runs because it failed)
GAIA_MIRROR_URLS = [u for u in ls.GAIA_TAP_URLS if "esac.esa.int" not in u]

# source_id // 2**35 is the nested HEALPix level-12 pixel of the source (Gaia DR3 documentation, gaia_source.source_id)
SOURCE_ID_HEALPIX_LEVEL = 12
SOURCE_ID_HEALPIX_SHIFT = 35
SOURCE_ID_MAX = 12 * 4**SOURCE_ID_HEALPIX_LEVEL * 2**SOURCE_ID_HEALPIX_SHIFT

# Index patches: start at level 4 (3,072 pixels of about 3.7 degrees), split a patch that fails into its four children,
# and give up below level 7
INDEX_START_LEVEL = 4
INDEX_MAX_LEVEL = 7
INDEX_SLICE_TIMEOUT_S = 150
INDEX_WORKERS = 2  # the mirrors ask for at most two queries at a time
# No point of a HEALPix pixel is further than this from its centre (radians, times nside). healpy's max_pixrad is
# 0.841 rad at nside 1 and 0.066 rad at nside 16 (1.06 / nside); 1.25 leaves room
PIXEL_RADIUS_TIMES_NSIDE = 1.25
# A sync answer this long may have been cut short by the service's row limit (DaCHS mirrors default to 2,000)
MIRROR_ROW_GUARD = 2000

GAIA_COLUMNS = (
    "source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "parallax_over_error",
    "pmra", "pmdec", "ruwe", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
    "teff_gspphot", "logg_gspphot", "mh_gspphot", "ebpminrp_gspphot", "random_index",
)

# AllWISE at IRSA. The cone is laid at the Gaia position moved back to the AllWISE epoch with the Gaia proper motion.
ALLWISE_TABLE = "allwise_p3as_psd"
ALLWISE_EPOCH_YR = 2010.5589  # mean epoch of the AllWISE Source Catalog positions (MJD 55400)
GAIA_DR3_EPOCH_YR = 2016.0
ALLWISE_CONE_ARCSEC = 10.0
ALLWISE_UPLOAD_TIMEOUT_S = 300
# A designation lookup scans the catalogue at IRSA: 295 s for 300 designations on 2026-11-26
ALLWISE_DESIGNATION_TIMEOUT_S = 900
TMASS_TABLE = "fp_psc"
TMASS_TIMEOUT_S = 180
IRSA_CHUNK = 250


# --------------------------------------------------------------------------------------------------------------
# Sky patches


def _compact_bits(v: int) -> int:
    """The even bits of `v`, packed together."""
    out = 0
    bit = 0
    while v:
        out |= (v & 1) << bit
        v >>= 2
        bit += 1
    return out


_JRLL = (2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4)
_JPLL = (1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7)


def healpix_nested_centre(level: int, pix: int) -> tuple[float, float]:
    """Centre (ra_deg, dec_deg) of a nested HEALPix pixel (Gorski et al. 2005, pix2ang in the NESTED scheme)."""
    nside = 1 << level
    npface = nside * nside
    if not 0 <= pix < 12 * npface:
        raise ValueError(f"pixel {pix} outside level {level}")
    face, ipf = divmod(pix, npface)
    ix = _compact_bits(ipf)
    iy = _compact_bits(ipf >> 1)
    jr = _JRLL[face] * nside - ix - iy - 1
    if jr < nside:  # north polar cap
        nr = jr
        z = 1.0 - nr * nr / (3.0 * npface)
        kshift = 0
    elif jr > 3 * nside:  # south polar cap
        nr = 4 * nside - jr
        z = nr * nr / (3.0 * npface) - 1.0
        kshift = 0
    else:  # equatorial belt
        nr = nside
        z = (2 * nside - jr) * 2.0 / (3.0 * nside)
        kshift = (jr - nside) & 1
    jp = (_JPLL[face] * nr + ix - iy + 1 + kshift) // 2
    if jp > 4 * nr:
        jp -= 4 * nr
    if jp < 1:
        jp += 4 * nr
    phi = (jp - (kshift + 1) * 0.5) * (math.pi / 2.0) / nr
    return math.degrees(phi) % 360.0, math.degrees(math.asin(max(-1.0, min(1.0, z))))


def source_id_range(level: int, pix: int) -> tuple[int, int]:
    """The source_id range [lo, hi) of one nested HEALPix pixel."""
    shift = SOURCE_ID_HEALPIX_SHIFT + 2 * (SOURCE_ID_HEALPIX_LEVEL - level)
    return pix << shift, (pix + 1) << shift


# ICRS to Galactic rotation (Hipparcos and Tycho Catalogues, ESA SP-1200, vol. 1, eq. 1.5.11)
_GAL = (
    (-0.0548755604162154, -0.8734370902348850, -0.4838350155487132),
    (+0.4941094278755837, -0.4448296299600112, +0.7469822444972189),
    (-0.8676661490190047, -0.1980763734312015, +0.4559837761750669),
)


def galactic_lb(ra_deg: float, dec_deg: float) -> tuple[float, float]:
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    v = (math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec))
    x, y, z = (sum(m * c for m, c in zip(row, v)) for row in _GAL)
    return math.degrees(math.atan2(y, x)) % 360.0, math.degrees(math.asin(max(-1.0, min(1.0, z))))


def pixel_may_hold_region(reg: str, cfg: PipelineConfig, level: int, pix: int) -> bool:
    """False only when no point of the pixel can pass the region's cut on Galactic coordinates."""
    c = {k: float(v) for k, v in cfg.live_ingestion.regions[reg].items()}
    margin = math.degrees(PIXEL_RADIUS_TIMES_NSIDE / (1 << level))
    gl, gb = galactic_lb(*healpix_nested_centre(level, pix))
    if reg == "bulge":
        dl = min(gl, 360.0 - gl)
        # A step in longitude is shorter on the sky by cos(b); the widest allowed |b| bounds the stretch
        l_margin = margin / max(0.1, math.cos(math.radians(min(89.0, c["abs_b_max_deg"] + margin))))
        return (dl <= c["gal_l_half_width_deg"] + l_margin
                and c["abs_b_min_deg"] - margin <= abs(gb) <= c["abs_b_max_deg"] + margin)
    if "min_abs_b_deg" in c:
        return abs(gb) > c["min_abs_b_deg"] - margin
    return True


# --------------------------------------------------------------------------------------------------------------
# The list of all stars of a region, read in sky patches


def _index_patch(where_gaia: str, reg: str, level: int, pix: int, cfg: PipelineConfig, cache: RawCache,
                 timeout_s: int) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    from oddstar.io import gaia_dr4

    lo, hi = source_id_range(level, pix)
    if gaia_dr4.is_dr4(cfg):
        # DR4 numbers carry the HEALPix pixel in the same bits; `where_gaia` is written with the DR3 column names
        table, where_gaia = f"{gaia_dr4.SCHEMA}.gaia_source", gaia_dr4.region_where(where_gaia)
    else:
        table = "gaiadr3.gaia_source"
    query = " ".join(
        f"""SELECT g.source_id, g.random_index FROM {table} AS g
            WHERE {where_gaia} AND g.source_id >= {lo} AND g.source_id < {hi}""".split()
    )
    try:
        rows, man, _ = ls._tap_query_cached(
            urls=GAIA_MIRROR_URLS, query=query, archive="gaia", release=f"{cfg.gaia.release}_{reg}_index_patch",
            cache=cache, timeout_s=timeout_s,
        )
        if len(rows) < MIRROR_ROW_GUARD:
            return rows, [man]
        failure: ArchiveAccessError | None = None
    except ArchiveAccessError as exc:
        failure = exc
    if level >= INDEX_MAX_LEVEL:
        if failure is not None:
            raise failure
        raise ArchiveAccessError(
            f"Index patch level {level} pixel {pix} returned {MIRROR_ROW_GUARD} rows or more: possibly cut short",
            retryable=False,
        )
    rows_all: list[dict[str, Any]] = []
    mans: list[ManifestRecord] = []
    for child in range(4 * pix, 4 * pix + 4):
        r, m = _index_patch(where_gaia, reg, level + 1, child, cfg, cache, timeout_s)
        rows_all.extend(r)
        mans.extend(m)
    return rows_all, mans


def mirror_answers(where_gaia: str, reg: str, cfg: PipelineConfig, cache: RawCache, timeout_s: int = 45) -> bool:
    """True when a mirror answers the smallest patch of the region index (one query, no splitting)."""
    pix = next(p for p in range(12 * 4**INDEX_MAX_LEVEL) if pixel_may_hold_region(reg, cfg, INDEX_MAX_LEVEL, p))
    try:
        _index_patch(where_gaia, reg, INDEX_MAX_LEVEL, pix, cfg, cache, timeout_s)
    except ArchiveAccessError:
        return False
    return True


def region_index_from_mirror(
    *,
    where_gaia: str,
    reg: str,
    cfg: PipelineConfig,
    cache: RawCache,
    store_as_signature: str | None = None,
    store_query_text: str = "",
    workers: int = INDEX_WORKERS,
    timeout_s: int = INDEX_SLICE_TIMEOUT_S,
) -> tuple[list[dict[str, Any]], ManifestRecord | None, list[ManifestRecord]]:
    """Every star of the region as {source_id, random_index}, read from a mirror in source_id ranges.

    The ranges are the HEALPix pixels that can hold part of the region; together with the region's own cut in the
    query they give the rows the one-query index gives. With `store_as_signature` the assembled list is stored as
    the index of that signature, so later calls read one stored answer.
    """
    pixels = [p for p in range(12 * 4**INDEX_START_LEVEL) if pixel_may_hold_region(reg, cfg, INDEX_START_LEVEL, p)]
    with ThreadPoolExecutor(max_workers=max(1, int(workers))) as pool:
        parts = list(pool.map(
            lambda p: _index_patch(where_gaia, reg, INDEX_START_LEVEL, p, cfg, cache, timeout_s), pixels,
        ))
    seen: dict[int, dict[str, Any]] = {}
    patch_mans: list[ManifestRecord] = []
    for rows, mans in parts:
        patch_mans.extend(mans)
        for r in rows:
            seen[int(r["source_id"])] = {"source_id": int(r["source_id"]), "random_index": int(r["random_index"])}
    index = sorted(seen.values(), key=lambda r: r["random_index"])
    stored: ManifestRecord | None = None
    if store_as_signature is not None:
        stored = cache.put(
            archive="gaia",
            release=f"{cfg.gaia.release}_{reg}_index",
            request_signature=store_as_signature,
            query_text=(
                f"[assembled from {len(patch_mans)} source_id ranges at a Gaia {str(cfg.gaia.release).upper()} mirror "
                f"({len(pixels)} HEALPix level-{INDEX_START_LEVEL} pixels), not one query] {store_query_text}"
            ),
            payload=json.dumps(index, sort_keys=True).encode("utf-8"),
            row_count=len(index),
            offline_fixture=False,
        )
    return index, stored, patch_mans


# --------------------------------------------------------------------------------------------------------------
# The joined rows of a list of stars


def _in_list(values: list[Any], quote: bool = False) -> str:
    if quote:
        for v in values:
            if "'" in str(v):
                raise ValueError(f"designation with a quote: {v!r}")
        return ",".join(f"'{v}'" for v in values)
    return ",".join(str(int(v)) for v in values)


def _float_or_none(v: Any) -> float | None:
    if v is None or (isinstance(v, str) and v.strip() == ""):
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _upload_votable(points: list[tuple[int, float, float]]) -> str:
    rows = "".join(f"<TR><TD>{sid}</TD><TD>{ra:.8f}</TD><TD>{dec:.8f}</TD></TR>" for sid, ra, dec in points)
    return (
        '<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>'
        '<FIELD name="sid" datatype="long"/><FIELD name="ra" datatype="double" unit="deg"/>'
        '<FIELD name="dec" datatype="double" unit="deg"/><DATA><TABLEDATA>' + rows +
        "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>"
    )


def _irsa_upload_query_cached(*, query: str, upload_xml: str, n_points: int, release: str, cache: RawCache,
                              timeout_s: int) -> tuple[list[dict[str, Any]], ManifestRecord]:
    """An IRSA TAP sync query that joins an uploaded table (`TAP_UPLOAD.up`), with RawCache provenance."""
    sig = hashlib.sha256(f"{ls.IRSA_TAP_URL}|upload-csv|{query}|{upload_xml}".encode("utf-8")).hexdigest()[:24]
    cached = cache.lookup("allwise", release, sig)
    if cached is not None and not cached.offline_fixture:
        return json.loads(cache.read_bytes(cached).decode("utf-8")), cached
    try:
        resp = requests.post(
            ls.IRSA_TAP_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "up,param:up", "QUERY": query},
            files={"up": ("up.xml", upload_xml, "application/x-votable+xml")},
            timeout=timeout_s,
        )
    except (requests.exceptions.Timeout, requests.exceptions.ConnectionError) as exc:
        raise ArchiveAccessError(f"IRSA upload query failed: {type(exc).__name__}: {exc}", retryable=True) from exc
    text = resp.text
    if resp.status_code != 200 or text.lstrip().startswith("<"):
        raise ArchiveAccessError(f"IRSA upload query failed (HTTP {resp.status_code}): {text[:250]}", retryable=True)
    rows = [dict(r) for r in csv.DictReader(io.StringIO(text))]
    man = cache.put(
        archive="allwise", release=release, request_signature=sig,
        query_text=f"{query} [TAP_UPLOAD.up: {n_points} positions]",
        payload=json.dumps(rows, sort_keys=True).encode("utf-8"), row_count=len(rows), offline_fixture=False,
    )
    return rows, man


_ALLWISE_COLS = ("designation, w1mpro, w1sigmpro, w2mpro, w2sigmpro, w3mpro, w3sigmpro, w4mpro, w4sigmpro, "
                 "cc_flags, ext_flg, ph_qual, ra, dec")


def _allwise_rows(wanted: dict[int, str], gaia: dict[int, dict[str, Any]], cache: RawCache,
                  ) -> tuple[dict[int, dict[str, Any]], list[ManifestRecord]]:
    """The AllWISE row of each star: {source_id: row}, `wanted` giving the designation Gaia's cross-match names."""
    out: dict[int, dict[str, Any]] = {}
    mans: list[ManifestRecord] = []
    dt = ALLWISE_EPOCH_YR - GAIA_DR3_EPOCH_YR
    sids = sorted(wanted)
    cols = ", ".join(f"aw.{c.strip()}" for c in _ALLWISE_COLS.split(","))
    query = " ".join(
        f"""SELECT up.sid, {cols} FROM {ALLWISE_TABLE} AS aw, TAP_UPLOAD.up AS up
            WHERE CONTAINS(POINT('ICRS', aw.ra, aw.dec), CIRCLE('ICRS', up.ra, up.dec, {ALLWISE_CONE_ARCSEC / 3600.0:.6f})) = 1""".split()
    )
    for i in range(0, len(sids), IRSA_CHUNK):
        chunk = sids[i : i + IRSA_CHUNK]
        points: list[tuple[int, float, float]] = []
        for sid in chunk:
            g = gaia[sid]
            dec = float(g["dec"])
            cosd = max(1e-6, math.cos(math.radians(dec)))
            ra = float(g["ra"]) + float(g.get("pmra") or 0.0) * dt / 3.6e6 / cosd
            points.append((sid, ra % 360.0, max(-90.0, min(90.0, dec + float(g.get("pmdec") or 0.0) * dt / 3.6e6))))
        rows, man = _irsa_upload_query_cached(
            query=query, upload_xml=_upload_votable(points), n_points=len(points), release="allwise_upload",
            cache=cache, timeout_s=ALLWISE_UPLOAD_TIMEOUT_S,
        )
        mans.append(man)
        for r in rows:
            sid = int(r["sid"])
            if wanted.get(sid) == str(r["designation"]).strip():
                out[sid] = r
    # A star whose AllWISE source lies outside the cone (a proper motion the catalogue does not describe) is asked
    # by name. This scans the catalogue and is slow, so it is kept for the few stars the cone missed.
    missing = [sid for sid in sids if sid not in out]
    by_name = {wanted[sid]: sid for sid in missing}
    names = sorted(by_name)
    for i in range(0, len(names), IRSA_CHUNK):
        q = f"SELECT {_ALLWISE_COLS} FROM {ALLWISE_TABLE} WHERE designation IN ({_in_list(names[i : i + IRSA_CHUNK], quote=True)})"
        rows, man, _ = ls._tap_query_cached(
            url=ls.IRSA_TAP_URL, query=q, archive="allwise", release="allwise", cache=cache,
            timeout_s=ALLWISE_DESIGNATION_TIMEOUT_S,
        )
        mans.append(man)
        for r in rows:
            sid_named = by_name.get(str(r["designation"]).strip())
            if sid_named is not None:
                out[sid_named] = r
    return out, mans


def _tmass_rows(wanted: dict[int, str], cache: RawCache) -> tuple[dict[int, dict[str, Any]], list[ManifestRecord]]:
    """The 2MASS point-source row of each star: {source_id: row}."""
    out: dict[int, dict[str, Any]] = {}
    mans: list[ManifestRecord] = []
    by_name: dict[str, list[int]] = {}
    for sid, name in wanted.items():
        by_name.setdefault(name, []).append(sid)
    names = sorted(by_name)
    for i in range(0, len(names), IRSA_CHUNK):
        q = (f"SELECT designation, j_m, j_msigcom, h_m, h_msigcom, k_m, k_msigcom, ph_qual FROM {TMASS_TABLE} "
             f"WHERE designation IN ({_in_list(names[i : i + IRSA_CHUNK], quote=True)})")
        rows, man, _ = ls._tap_query_cached(
            url=ls.IRSA_TAP_URL, query=q, archive="2mass", release="fp_psc", cache=cache, timeout_s=TMASS_TIMEOUT_S,
        )
        mans.append(man)
        for r in rows:
            for sid in by_name.get(str(r["designation"]).strip(), []):
                out[sid] = r
    return out, mans


def _mirror_query(query: str, release: str, cache: RawCache, mans: list[ManifestRecord]) -> list[dict[str, Any]]:
    rows, man, _ = ls._tap_query_cached(
        urls=GAIA_MIRROR_URLS, query=" ".join(query.split()), archive="gaia", release=release, cache=cache, timeout_s=90,
    )
    if len(rows) >= MIRROR_ROW_GUARD:
        raise ArchiveAccessError(f"Mirror answer of {len(rows)} rows may be cut short", retryable=False)
    mans.append(man)
    return rows


def _best_neighbour_queries(inl: str) -> tuple[str, str]:
    """The AllWISE and 2MASS best-neighbour lookups of Gaia DR3 for a list of DR3 source numbers."""
    return (
        "SELECT source_id, original_ext_source_id, number_of_neighbours, number_of_mates "
        f"FROM gaiadr3.allwise_best_neighbour WHERE source_id IN ({inl})",
        "SELECT source_id, original_ext_source_id, number_of_neighbours, number_of_mates "
        f"FROM gaiadr3.tmass_psc_xsc_best_neighbour WHERE source_id IN ({inl})",
    )


def dr3_best_neighbours(dr3_ids: list[int], cache: RawCache, cfg: PipelineConfig | None = None,
                        ) -> tuple[dict[int, dict[str, Any]], dict[int, dict[str, Any]], list[ManifestRecord]]:
    """Gaia DR3's AllWISE and 2MASS best-neighbour rows by DR3 source number: ({id: row}, {id: row}, manifests).

    Used under Gaia DR4, which has no cross-match tables to the two catalogues: the star's DR3 number comes from
    `gaiadr4.dr3_neighbourhood`. The mirrors are asked first, with the query text and the cache label of the DR3
    mirror route, so an answer stored by a DR3 run is used again; the ESA archive is asked when no mirror answers.
    With `cfg`, a DR3 number held by a stored region catalogue (`gaia_dr4_region`: the same two tables, read from
    the release files) is not asked for.
    """
    awn: dict[int, dict[str, Any]] = {}
    tmn: dict[int, dict[str, Any]] = {}
    mans: list[ManifestRecord] = []
    ids = sorted({int(i) for i in dr3_ids})
    if cfg is not None:
        from oddstar.io import gaia_dr4_region

        s_awn, s_tmn, s_mans = gaia_dr4_region.stored_best_neighbours(ids, cfg, cache)
        awn.update({i: r for i, r in s_awn.items() if r is not None})
        tmn.update({i: r for i, r in s_tmn.items() if r is not None})
        mans.extend(s_mans)
        ids = [i for i in ids if i not in s_awn]
    for i in range(0, len(ids), 500):
        q_aw, q_tm = _best_neighbour_queries(_in_list(ids[i : i + 500]))
        for query, label, into in ((q_aw, "allwise_bn", awn), (q_tm, "tmass_bn", tmn)):
            try:
                rows = _mirror_query(query, f"dr3_mirror_{label}", cache, mans)
            except ArchiveAccessError:
                rows, man, _ = ls._tap_query_cached(url=ls.GAIA_TAP_URL, query=" ".join(query.split()), archive="gaia",
                                                    release=f"dr3_esa_{label}", cache=cache, timeout_s=90, busy_waits_s=())
                mans.append(man)
            for r in rows:
                into[int(r["source_id"])] = r
    return awn, tmn, mans


def joined_rows_from_mirror(source_ids: list[Any], cfg: PipelineConfig, cache: RawCache,
                            ) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """The rows the ESA sample join returns for these stars, read from a Gaia mirror and IRSA.

    Same columns and same cuts as `live_survey._select_columns_sql`, `_join_and_phot_cuts_sql` and
    `_phot_quality_where_sql`; a star that fails a cut or lacks a catalogue row is absent, as in the join.
    Rows are sorted by random_index. Under Gaia DR4 the rows come from `gaia_dr4.joined_rows`.
    """
    from oddstar.io import gaia_dr4

    if gaia_dr4.is_dr4(cfg):
        return gaia_dr4.joined_rows(source_ids, cfg, cache)
    ids = sorted({int(s) for s in source_ids})
    if not ids:
        return [], []
    rel = cfg.gaia.release
    mans: list[ManifestRecord] = []

    gaia: dict[int, dict[str, Any]] = {}
    awn: dict[int, dict[str, Any]] = {}
    tmn: dict[int, dict[str, Any]] = {}
    for i in range(0, len(ids), 500):
        inl = _in_list(ids[i : i + 500])
        for r in _mirror_query(f"SELECT {', '.join(GAIA_COLUMNS)} FROM gaiadr3.gaia_source WHERE source_id IN ({inl})",
                               f"{rel}_mirror_source", cache, mans):
            gaia[int(r["source_id"])] = r
        q_aw, q_tm = _best_neighbour_queries(inl)
        for r in _mirror_query(q_aw, f"{rel}_mirror_allwise_bn", cache, mans):
            awn[int(r["source_id"])] = r
        for r in _mirror_query(q_tm, f"{rel}_mirror_tmass_bn", cache, mans):
            tmn[int(r["source_id"])] = r
    rows, j_mans = join_catalogue_rows(ids, gaia, awn, tmn, cfg, cache)
    return rows, [*mans, *j_mans]


def join_catalogue_rows(ids: list[int], gaia: dict[int, dict[str, Any]], awn: dict[int, dict[str, Any]],
                        tmn: dict[int, dict[str, Any]], cfg: PipelineConfig, cache: RawCache,
                        ) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """Apply the cross-match cuts and add the AllWISE and 2MASS rows from IRSA.

    `gaia`, `awn` and `tmn` are keyed by the star's number in the release in use; `gaia` rows are at epoch 2016.0.
    """
    li = cfg.live_ingestion
    mans: list[ManifestRecord] = []
    keep = [
        sid for sid in ids
        if sid in gaia and sid in awn and sid in tmn
        and int(awn[sid]["number_of_neighbours"]) == int(li.allwise_number_of_neighbours)
        and int(awn[sid]["number_of_mates"]) == int(li.allwise_number_of_mates)
        and int(tmn[sid]["number_of_neighbours"]) == int(li.tmass_number_of_neighbours)
        and int(tmn[sid]["number_of_mates"]) == int(li.tmass_number_of_mates)
        and str(awn[sid].get("original_ext_source_id") or "").strip()
        and str(tmn[sid].get("original_ext_source_id") or "").strip()
    ]
    aw, aw_mans = _allwise_rows({sid: str(awn[sid]["original_ext_source_id"]).strip() for sid in keep}, gaia, cache)
    tm, tm_mans = _tmass_rows({sid: str(tmn[sid]["original_ext_source_id"]).strip() for sid in keep}, cache)
    mans.extend(aw_mans)
    mans.extend(tm_mans)

    out: list[dict[str, Any]] = []
    for sid in keep:
        a, t = aw.get(sid), tm.get(sid)
        if a is None or t is None:
            continue
        row: dict[str, Any] = dict(gaia[sid])
        row["source_id"] = sid
        row["random_index"] = int(gaia[sid]["random_index"])
        row.update({
            "wise_designation": str(a["designation"]).strip(),
            "w1mpro": _float_or_none(a.get("w1mpro")), "w1mpro_error": _float_or_none(a.get("w1sigmpro")),
            "w2mpro": _float_or_none(a.get("w2mpro")), "w2mpro_error": _float_or_none(a.get("w2sigmpro")),
            "w3mpro": _float_or_none(a.get("w3mpro")), "w3mpro_error": _float_or_none(a.get("w3sigmpro")),
            "w4mpro": _float_or_none(a.get("w4mpro")), "w4mpro_error": _float_or_none(a.get("w4sigmpro")),
            "cc_flags": None if a.get("cc_flags") is None else str(a["cc_flags"]).strip(),
            "ext_flag": None if _float_or_none(a.get("ext_flg")) is None else int(float(a["ext_flg"])),
            "ph_qual": None if a.get("ph_qual") is None else str(a["ph_qual"]).strip(),
            "wise_ra": _float_or_none(a.get("ra")), "wise_dec": _float_or_none(a.get("dec")),
            "allwise_n_neighbours": int(awn[sid]["number_of_neighbours"]),
            "j_m": _float_or_none(t.get("j_m")), "j_msigcom": _float_or_none(t.get("j_msigcom")),
            "h_m": _float_or_none(t.get("h_m")), "h_msigcom": _float_or_none(t.get("h_msigcom")),
            "ks_m": _float_or_none(t.get("k_m")), "ks_msigcom": _float_or_none(t.get("k_msigcom")),
            "tmass_ph_qual": None if t.get("ph_qual") is None else str(t["ph_qual"]).strip(),
        })
        if any(row[k] is None for k in ("w1mpro_error", "w2mpro_error", "w3mpro_error",
                                        "j_msigcom", "h_msigcom", "ks_msigcom")):
            continue
        out.append(row)
    out.sort(key=lambda r: int(r["random_index"]))
    return out, mans
