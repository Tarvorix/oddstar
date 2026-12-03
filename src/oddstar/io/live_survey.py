"""Live multi-archive TAP ingestion and vetting enrichment for real sky searches."""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import threading
import time
import xml.etree.ElementTree as ET
from typing import Any

import numpy as np
import requests

from oddstar.config import PipelineConfig
from oddstar.errors import ArchiveAccessError
from oddstar.io.cache import RawCache
from oddstar.io.optical_timeseries import (
    _call_with_deadline,
    fetch_asassn_lightcurve,
    fetch_tess_pipeline_pair,
    fetch_ztf_lightcurve,
)
from oddstar.io.physics import (
    BAND_EXTINCTION_AV,
    angular_separation_arcsec,
    mag_err_to_flux_err_mjy,
    mag_to_flux_mjy,
    propagate_position,
)
from oddstar.io import gaia_dr4
from oddstar.io.cutouts import fetch_allwise_cutouts, fetch_ps1_stack_cutout, measure_wise_cutouts
from oddstar.io.high_energy import fetch_galex_sources, heasarc_cone
from oddstar.io.skybot import skybot_cone_search
from oddstar.io.storage import equatorial_to_galactic
from oddstar.io.vetting_queries import fetch_irsa_dust, fetch_subarcsec_imaging, target_excess_mjy
from oddstar.schemas import ManifestRecord

GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_TAP_URLS = [
    "https://gea.esac.esa.int/tap-server/tap/sync",
    "https://gaia.ari.uni-heidelberg.de/tap/sync",
    "https://gaia.aip.de/tap/sync",
]
# Services that refuse FORMAT=json (HTTP 400 "This response format is not supported") and answer FORMAT=votable with
# a TABLEDATA VOTable (probed 2026-11-18, while the ESA archive was down for maintenance)
TAP_VOTABLE_ONLY_URLS = ("https://gaia.aip.de/tap/sync",)
IRSA_GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
# A Gator answer may take this many times its socket timeout in total before it is abandoned (a socket timeout
# bounds only the gap between bytes, so a trickling answer would otherwise never end)
GATOR_TOTAL_TIMEOUT_FACTOR = 3.0
# The comparison-star cone is filtered by the archive to the target's W1 +/- (neowise_comparison_mag_window + this)
NEOWISE_COMPARISON_FETCH_MARGIN_MAG = 0.25
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
NOIRLAB_TAP_URL = "https://datalab.noirlab.edu/tap/sync"
LS_DR10_CONE_ARCSEC = 17.0  # circumscribes the former +/-12 arcsec box; rows are filtered by separation downstream
MAST_PS1_DR2_URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json"
VIZIER_TAP_URL = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
VIZIER_TAP_URLS = [
    "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync",
]
VIZIER_TSV_URLS = [
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
    "https://vizier.cds.unistra.fr/viz-bin/asu-tsv",
]
# Waits between rounds when a TAP service says it is busy (HTTP 429). The ESA Gaia sync queue stayed full for more
# than ten minutes in the 2026-11-17 live test; these waits total about thirteen minutes before the query gives up.
TAP_BUSY_WAITS_S: tuple[float, ...] = (20.0, 60.0, 180.0, 480.0)
SIMBAD_TAP_URL = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
SIMBAD_TAP_URLS = [
    "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
    "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
]
# Tried after the two above and not part of the cache key, so answers stored before it was added are still served.
# On 2026-11-19 the CfA mirror accepted connections and never answered and the Strasbourg address answered HTTP 404:
# 68 flagged stars were vetted without a SIMBAD answer. The mirror at IDIA (South Africa) served the same queries.
SIMBAD_TAP_FALLBACK_URLS = [
    "https://simbad.idia.ac.za/simbad/sim-tap/sync",
]
# A TAP endpoint that failed this many times in a row in this process is tried after the others (not dropped): a
# mirror that hangs otherwise costs its full timeout on every query of a long vetting run. A busy answer (HTTP 429)
# is not a failure here.
TAP_ENDPOINT_DEMOTE_AFTER = 2
_tap_endpoint_failures: dict[str, int] = {}
_tap_endpoint_lock = threading.Lock()


def reset_tap_endpoint_health() -> None:
    with _tap_endpoint_lock:
        _tap_endpoint_failures.clear()


def _note_tap_endpoint(endpoint: str, ok: bool) -> None:
    with _tap_endpoint_lock:
        _tap_endpoint_failures[endpoint] = 0 if ok else _tap_endpoint_failures.get(endpoint, 0) + 1


def _tap_endpoint_order(candidates: list[str]) -> list[str]:
    """The endpoints in their listed order, those that keep failing moved behind the rest."""
    with _tap_endpoint_lock:
        failing = {c for c in candidates if _tap_endpoint_failures.get(c, 0) >= TAP_ENDPOINT_DEMOTE_AFTER}
    return [c for c in candidates if c not in failing] + [c for c in candidates if c in failing]


def _parse_ipac_table(text: str) -> list[dict[str, Any]]:
    """Parse an IRSA Gator IPAC ASCII table (outfmt=1) into a list of row dicts."""
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("\\")]
    if len(lines) < 4 or not lines[0].lstrip().startswith("|"):
        return []
    header = lines[0]
    spans: list[tuple[str, int, int]] = []
    pos = header.find("|")
    while pos != -1:
        nxt = header.find("|", pos + 1)
        if nxt == -1:
            break
        col = header[pos + 1 : nxt].strip()
        if col:
            spans.append((col, pos + 1, nxt))
        pos = nxt
    if not spans:
        return []

    rows: list[dict[str, Any]] = []
    for ln in lines:
        if ln.lstrip().startswith("|"):
            continue
        row: dict[str, Any] = {}
        for idx, (col, start, end) in enumerate(spans):
            raw = ln[start:] if idx == len(spans) - 1 else ln[start:end]
            val = raw.strip()
            row[col] = None if val in {"", "null", "NULL", "NaN", "nan"} else val
        rows.append(row)
    return rows


def _parse_vizier_tsv(text: str) -> list[dict[str, Any]]:
    """Parse a VizieR asu-tsv response into a list of dicts.

    The table block is: column names, units, a line of dashes, then data rows. The dashes line anchors the parse, so
    a table printed with its header and no data rows gives [] (and never the units line as a row).
    """
    lines = [
        ln
        for ln in text.splitlines()
        if ln.strip() and not ln.startswith("#")
    ]
    dash = next((i for i, ln in enumerate(lines) if set(ln.replace("\t", "").strip()).issubset({"-", " "})), None)
    if dash is not None:
        if dash == 0:
            return []
        cols = [c.strip() for c in lines[dash - 2 if dash >= 2 else dash - 1].split("\t")]
        body = lines[dash + 1 :]
    else:
        if len(lines) < 2:
            return []
        cols = [c.strip() for c in lines[0].split("\t")]
        # No dashes line: skip a unit row under the header when at least one data row follows it
        body = lines[2 if len(lines) >= 3 else 1 :]
    rows: list[dict[str, Any]] = []
    for ln in body:
        vals = [v.strip() for v in ln.split("\t")]
        if len(vals) < len(cols):
            vals.extend([""] * (len(cols) - len(vals)))
        row = {c: (None if v == "" else v) for c, v in zip(cols, vals)}
        rows.append(row)
    return rows


_VOTABLE_JSON_INT_TYPES = {"short", "int", "long", "unsignedByte"}
_VOTABLE_JSON_FLOAT_TYPES = {"float", "double"}


def _rows_from_tap_json(data: Any) -> list[dict[str, Any]]:
    """Rows of a TAP `FORMAT=json` answer, in either layout the archives use; any other layout is an error.

    - ESA Gaia, SIMBAD and GAVO services answer `{"metadata": [{"name": ...}], "data": [[...], ...]}` with typed
      values. The Heidelberg Gaia mirror writes each data row as an object keyed by column name instead of a list;
      until 2026-11-18 such rows were zipped key against key and then rejected, so that mirror never answered.
    - IRSA answers a VOTable written out as JSON: `{"VOTABLE": {"RESOURCE_ARRAY": [{"INFO_ARRAY": [...],
      "TABLE": {"FIELD_ARRAY": [{"<xmlattr>": {"name", "datatype"}}], "DATA": {"TABLEDATA": [[...]]}}}]}}`, every
      value a string. Until 2026-11-17 this layout was read as "no rows" without an error, so every IRSA TAP query
      looked like an empty answer. Values are converted by the field's datatype; an empty string is a null.

    A layout that is neither raises ValueError: an unreadable answer must never be recorded as an empty one.
    """
    if isinstance(data, dict) and isinstance(data.get("metadata"), list) and isinstance(data.get("data"), list):
        cols = [m["name"] for m in data["metadata"]]
        out: list[dict[str, Any]] = []
        for r in data["data"]:
            if isinstance(r, dict):  # the Heidelberg mirror: one object per row, keyed by column name
                if set(r) != set(cols):
                    raise ValueError("TAP JSON row object does not match the metadata columns")
                out.append({c: r[c] for c in cols})
            elif isinstance(r, list) and len(r) == len(cols):
                out.append(dict(zip(cols, r)))
            else:
                raise ValueError("TAP JSON row does not match the metadata columns")
        return out
    if isinstance(data, dict) and isinstance(data.get("VOTABLE"), dict):
        resources = data["VOTABLE"].get("RESOURCE_ARRAY")
        if resources is None and "RESOURCE" in data["VOTABLE"]:
            resources = [data["VOTABLE"]["RESOURCE"]]
        for res in resources or []:
            infos = res.get("INFO_ARRAY") or ([res["INFO"]] if "INFO" in res else [])
            status = {str((i.get("<xmlattr>") or {}).get("name")): str((i.get("<xmlattr>") or {}).get("value")) for i in infos}
            if status.get("QUERY_STATUS", "OK") != "OK":
                raise ValueError(f"TAP QUERY_STATUS={status.get('QUERY_STATUS')}")
            table = res.get("TABLE")
            if not isinstance(table, dict):
                continue
            fields = table.get("FIELD_ARRAY")
            if fields is None and "FIELD" in table:
                fields = [table["FIELD"]]
            tabledata = (table.get("DATA") or {}).get("TABLEDATA")
            if not isinstance(fields, list) or not isinstance(tabledata, list):
                raise ValueError("VOTable-JSON answer without FIELD_ARRAY or DATA.TABLEDATA")
            attrs = [f.get("<xmlattr>") or {} for f in fields]
            names = [str(a["name"]) for a in attrs]
            kinds = [(str(a.get("datatype")), a.get("arraysize")) for a in attrs]
            rows: list[dict[str, Any]] = []
            for raw in tabledata:
                if not isinstance(raw, list) or len(raw) != len(names):
                    raise ValueError("VOTable-JSON row does not match its FIELD list")
                row: dict[str, Any] = {}
                for name, (dtype, arraysize), val in zip(names, kinds, raw):
                    if val is None or (isinstance(val, str) and val.strip() == ""):
                        row[name] = None
                    elif arraysize is None and dtype in _VOTABLE_JSON_INT_TYPES:
                        row[name] = int(val)
                    elif arraysize is None and dtype in _VOTABLE_JSON_FLOAT_TYPES:
                        f = float(val)
                        row[name] = f if math.isfinite(f) else None
                    else:
                        row[name] = val
                rows.append(row)
            return rows
        raise ValueError("VOTable-JSON answer without a result TABLE")
    keys = sorted(data)[:6] if isinstance(data, dict) else type(data).__name__
    raise ValueError(f"unrecognised TAP JSON layout (top-level {keys})")


def _rows_from_tap_votable(payload: bytes) -> list[dict[str, Any]]:
    """Rows of a TAP answer written as a VOTable with TABLEDATA cells, values converted by each FIELD's datatype.

    Columns are named by the FIELD `name` (the Potsdam mirror gives `source_id` the ID "datalinkID"). An empty cell
    is a null. Raises ValueError when the answer is not XML, its QUERY_STATUS is not OK (an OVERFLOW answer is cut
    short and is not accepted), it holds no table, or the table is not TABLEDATA.
    """
    try:
        root = ET.fromstring(payload)
    except ET.ParseError as exc:
        raise ValueError(f"TAP answer is not XML: {str(exc)[:120]}") from exc
    strip = lambda tag: str(tag).rsplit("}", 1)[-1]  # noqa: E731 - drop the VOTable namespace
    for info in (el for el in root.iter() if strip(el.tag) == "INFO" and el.get("name") == "QUERY_STATUS"):
        if str(info.get("value", "")).upper() != "OK":
            raise ValueError(f"TAP QUERY_STATUS={info.get('value')}: {(info.text or '').strip()[:160]}")
    table = next((el for el in root.iter() if strip(el.tag) == "TABLE"), None)
    if table is None:
        raise ValueError("VOTable answer without a TABLE")
    fields = [(str(el.get("name")), str(el.get("datatype")), el.get("arraysize")) for el in table if strip(el.tag) == "FIELD"]
    data = next((el for el in table if strip(el.tag) == "DATA"), None)
    tabledata = next((el for el in data if strip(el.tag) == "TABLEDATA"), None) if data is not None else None
    if data is not None and tabledata is None:
        raise ValueError("VOTable answer is not TABLEDATA")
    rows: list[dict[str, Any]] = []
    for tr in (el for el in (tabledata if tabledata is not None else []) if strip(el.tag) == "TR"):
        cells = [(td.text or "").strip() for td in tr if strip(td.tag) == "TD"]
        if len(cells) != len(fields):
            raise ValueError("VOTable row does not match its FIELD list")
        row: dict[str, Any] = {}
        for (name, dtype, arraysize), val in zip(fields, cells):
            if val == "":
                row[name] = None
            elif arraysize is None and dtype in _VOTABLE_JSON_INT_TYPES:
                row[name] = int(val)
            elif arraysize is None and dtype in _VOTABLE_JSON_FLOAT_TYPES:
                f = float(val)
                row[name] = f if math.isfinite(f) else None
            elif arraysize is None and dtype == "boolean":
                if val.lower() not in ("true", "t", "1", "false", "f", "0"):
                    raise ValueError(f"VOTable boolean cell '{val[:20]}'")
                row[name] = val.lower() in ("true", "t", "1")
            else:
                row[name] = val
        rows.append(row)
    return rows


def _tap_signature(candidates: list[str], query: str) -> str:
    """Cache key of a TAP query. IRSA answers stored before its layout was understood are all `[]`, whatever the
    archive really said, so queries that can reach IRSA carry a marker that keeps those stored answers out."""
    marker = "|votable-json-v1" if any("irsa.ipac.caltech.edu" in c for c in candidates) else ""
    return hashlib.sha256(f"{'|'.join(candidates)}|{query}{marker}".encode("utf-8")).hexdigest()[:24]


def _tap_query_cached(
    *,
    url: str | None = None,
    urls: list[str] | None = None,
    query: str,
    archive: str,
    release: str,
    cache: RawCache,
    timeout_s: int = 45,
    busy_waits_s: tuple[float, ...] = TAP_BUSY_WAITS_S,
    sleep: Any = None,
    fallback_urls: list[str] | None = None,
) -> tuple[list[dict[str, Any]], ManifestRecord, bool]:
    """Execute an ADQL sync TAP query with mirror fallback and content-addressed RawCache provenance.

    `fallback_urls` are further mirrors of the same service, tried after `urls`; they are not part of the cache
    key. An endpoint that failed `TAP_ENDPOINT_DEMOTE_AFTER` times in a row in this process is tried last.

    An endpoint that answers HTTP 429 (or 503 with a Retry-After header) is busy, not broken: the ESA Gaia archive
    does this for minutes at a time when its sync queue is full, and it is the only service that holds the
    AllWISE/2MASS original tables the sample joins need. When no endpoint answered and at least one was busy, the
    whole round is retried after each wait in `busy_waits_s`.
    """
    candidates = urls or ([url] if url else [])
    if not candidates:
        raise ArchiveAccessError(f"No TAP URLs configured for {archive}", retryable=False)

    sig = _tap_signature(candidates, query)
    cached = cache.lookup(archive, release, sig)
    if cached is not None and not cached.offline_fixture:
        rows = json.loads(cache.read_bytes(cached).decode("utf-8"))
        return rows, cached, True

    errors: list[str] = []
    waits = list(busy_waits_s)
    do_sleep = sleep if sleep is not None else time.sleep
    endpoints = candidates + [u for u in (fallback_urls or []) if u not in candidates]
    while True:
        errors = []
        busy = False
        for endpoint in _tap_endpoint_order(endpoints):
            try:
                fmt = "votable" if endpoint in TAP_VOTABLE_ONLY_URLS else "json"
                resp = requests.post(
                    endpoint,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt, "QUERY": query},
                    timeout=timeout_s,
                )
                headers = getattr(resp, "headers", None) or {}
                if resp.status_code != 200:
                    if resp.status_code == 429 or (resp.status_code == 503 and headers.get("Retry-After")):
                        busy = True
                    else:
                        _note_tap_endpoint(endpoint, ok=False)
                    errors.append(f"{endpoint}: HTTP {resp.status_code}")
                    continue
                if "text/html" in str(headers.get("Content-Type", "")).lower():
                    # The ESA archive answers HTTP 200 with its downtime page while it is in maintenance
                    _note_tap_endpoint(endpoint, ok=False)
                    errors.append(f"{endpoint}: an HTML page instead of a TAP answer (service down or in maintenance)")
                    continue
                rows = _rows_from_tap_votable(resp.content) if fmt == "votable" else _rows_from_tap_json(resp.json())
                cols = list(rows[0]) if rows else []
                # Some GAVO DaCHS mirrors echo header row when FORMAT=json isn't honored
                if rows and cols and str(rows[0].get(cols[0])) == cols[0]:
                    errors.append(f"{endpoint}: non-JSON TAP echo")
                    continue
                _note_tap_endpoint(endpoint, ok=True)
                payload = json.dumps(rows, sort_keys=True).encode("utf-8")
                manifest = cache.put(
                    archive=archive,
                    release=release,
                    request_signature=sig,
                    query_text=query,
                    payload=payload,
                    row_count=len(rows),
                    offline_fixture=False,
                )
                return rows, manifest, False
            except Exception as exc:
                if isinstance(exc, (requests.exceptions.Timeout, requests.exceptions.ConnectionError)):
                    _note_tap_endpoint(endpoint, ok=False)
                errors.append(f"{endpoint}: {type(exc).__name__}: {exc}")
        if not busy or not waits:
            break
        do_sleep(waits.pop(0))

    raise ArchiveAccessError(
        f"TAP query to {archive} failed across {len(endpoints)} endpoint(s)"
        + (f" after {len(busy_waits_s) - len(waits)} wait(s) on a busy service" if busy else "")
        + f": {'; '.join(errors)}",
        retryable=True,
    )


def _tap_csv_query_cached(
    *,
    url: str,
    query: str,
    archive: str,
    release: str,
    cache: RawCache,
    timeout_s: int = 25,
) -> tuple[list[dict[str, Any]], ManifestRecord, bool]:
    """Execute a TAP sync query with FORMAT=csv (used for NOIRLab DataLab) and RawCache provenance."""
    import csv
    import io

    sig = hashlib.sha256(f"{url}|csv|{query}".encode("utf-8")).hexdigest()[:24]
    cached = cache.lookup(archive, release, sig)
    if cached is not None and not cached.offline_fixture:
        rows = json.loads(cache.read_bytes(cached).decode("utf-8"))
        return rows, cached, True

    resp = requests.post(
        url,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
        timeout=timeout_s,
    )
    if resp.status_code != 200 or resp.text.lstrip().startswith("<"):
        raise ArchiveAccessError(
            f"CSV TAP query to {archive} failed (HTTP {resp.status_code}): {resp.text[:250]}",
            retryable=True,
        )
    reader = csv.DictReader(io.StringIO(resp.text))
    rows = [
        {k: (None if v in {"", "null", "NULL", "NaN", "nan"} else v) for k, v in r.items()}
        for r in reader
    ]
    payload = json.dumps(rows, sort_keys=True).encode("utf-8")
    manifest = cache.put(
        archive=archive,
        release=release,
        request_signature=sig,
        query_text=query,
        payload=payload,
        row_count=len(rows),
        offline_fixture=False,
    )
    return rows, manifest, False


def _gator_cone_cached(
    *,
    catalog: str,
    ra: float,
    dec: float,
    radius_arcsec: float,
    archive: str,
    release: str,
    cache: RawCache,
    timeout_s: int = 20,
    selcols: str | None = None,
    constraints: str | None = None,
) -> tuple[list[dict[str, Any]], ManifestRecord, bool]:
    """Execute an IRSA Gator cone query with RawCache provenance.

    `selcols` restricts the returned columns and `constraints` is a Gator row filter (SQL, e.g.
    "w1mpro between 11.0 and 13.0") applied by the archive. Both are part of the cache key.
    """
    query_desc = f"GATOR {catalog} cone({ra:.6f}, {dec:+.6f}, {radius_arcsec:.2f} arcsec)"
    if selcols:
        query_desc += f" selcols={selcols}"
    if constraints:
        query_desc += f" constraints={constraints}"
    sig = hashlib.sha256(f"{IRSA_GATOR_URL}|{query_desc}".encode("utf-8")).hexdigest()[:24]
    cached = cache.lookup(archive, release, sig)
    if cached is not None and not cached.offline_fixture:
        rows = json.loads(cache.read_bytes(cached).decode("utf-8"))
        return rows, cached, True

    gator_params = {
        "catalog": catalog,
        "spatial": "cone",
        "radius": f"{radius_arcsec:.2f}",
        "radunits": "arcsec",
        "objstr": f"{ra:.6f} {dec:+.6f}",
        "outfmt": "1",
    }
    if selcols:
        gator_params["selcols"] = selcols
    if constraints:
        gator_params["constraints"] = constraints
    try:
        resp = _call_with_deadline(lambda: requests.get(IRSA_GATOR_URL, params=gator_params, timeout=timeout_s),
                                   GATOR_TOTAL_TIMEOUT_FACTOR * timeout_s, f"GATOR {catalog}")
    except TimeoutError as exc:
        raise ArchiveAccessError(f"IRSA Gator query for {catalog} did not finish: {exc}", retryable=True) from exc
    if resp.status_code != 200 or '[struct stat="ERROR"' in resp.text[:400]:
        raise ArchiveAccessError(
            f"IRSA Gator query for {catalog} failed (HTTP {resp.status_code}): {resp.text[:250]}",
            retryable=True,
        )
    rows = _parse_ipac_table(resp.text)
    payload = json.dumps(rows, sort_keys=True).encode("utf-8")
    manifest = cache.put(
        archive=archive,
        release=release,
        request_signature=sig,
        query_text=query_desc,
        payload=payload,
        row_count=len(rows),
        offline_fixture=False,
    )
    return rows, manifest, False


def _mast_ps1_cone_cached(
    *,
    ra: float,
    dec: float,
    radius_deg: float,
    cache: RawCache,
    timeout_s: int = 20,
) -> tuple[list[dict[str, Any]], ManifestRecord, bool]:
    """Query MAST Pan-STARRS DR2 mean object catalog REST JSON API with caching."""
    query_desc = f"MAST_PS1_DR2 cone({ra:.6f}, {dec:+.6f}, {radius_deg:.6f} deg)"
    sig = hashlib.sha256(f"{MAST_PS1_DR2_URL}|{query_desc}".encode("utf-8")).hexdigest()[:24]
    cached = cache.lookup("deep_optical", "ps1_dr2", sig)
    if cached is not None and not cached.offline_fixture:
        rows = json.loads(cache.read_bytes(cached).decode("utf-8"))
        return rows, cached, True

    resp = requests.get(
        MAST_PS1_DR2_URL,
        params={"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": f"{radius_deg:.6f}"},
        timeout=timeout_s,
    )
    if resp.status_code != 200:
        raise ArchiveAccessError(
            f"MAST PS1 DR2 returned HTTP {resp.status_code}: {resp.text[:250]}",
            retryable=True,
        )
    js = resp.json()
    cols = [c["name"] for c in js.get("info", [])]
    rows = [dict(zip(cols, raw)) for raw in js.get("data", [])]
    payload = json.dumps(rows, sort_keys=True).encode("utf-8")
    manifest = cache.put(
        archive="deep_optical",
        release="ps1_dr2",
        request_signature=sig,
        query_text=query_desc,
        payload=payload,
        row_count=len(rows),
        offline_fixture=False,
    )
    return rows, manifest, False


# A position where each VizieR table queried through asu-tsv certainly has rows (ra, dec, radius_arcsec). A mirror
# that does not hold a table answers HTTP 200 with metadata and zero rows for every cone (seen live 2026-11-17 on the
# CfA mirror for GALEX and eRASS1), which is indistinguishable from "no source here". An empty answer is therefore
# accepted from a mirror only after that mirror returned rows for the table at its canary position.
VIZIER_CANARY_CONES: dict[str, tuple[float, float, float]] = {
    "VIII/65/nvss": (187.277915, 2.052388, 60.0),  # 3C 273
    "II/349/ps1": (150.119000, 2.205800, 30.0),  # COSMOS field centre
}
_vizier_mirror_serves: dict[tuple[str, str], bool] = {}


def _strip_leaked_cgi_headers(text: str) -> str:
    """Drop CGI header lines a mirror sometimes leaks ahead of the body (seen live on the CfA mirror)."""
    lines = text.splitlines()
    for i, ln in enumerate(lines[:20]):
        if ln.startswith("#"):
            head = lines[:i]
            if all((not h.strip()) or re.match(r"^[A-Za-z][A-Za-z0-9-]*:\s", h) for h in head):
                return "\n".join(lines[i:]) + "\n"
            return text
    return text


def _vizier_tsv_get(base: str, source: str, ra: float, dec: float, radius_arcsec: float, timeout_s: int) -> list[dict[str, Any]]:
    resp = requests.get(
        base,
        params={
            "-source": source,
            "-c": f"{ra:.6f} {dec:+.6f}",
            "-c.r": f"{radius_arcsec:.2f}",
            "-c.u": "arcsec",
            "-out.max": "50",
        },
        timeout=timeout_s,
    )
    body = _strip_leaked_cgi_headers(resp.text) if resp.status_code == 200 else ""
    if resp.status_code != 200 or not body.strip().startswith("#"):
        raise ArchiveAccessError(f"HTTP {resp.status_code}" + ("" if resp.status_code != 200 else " with a non-VizieR body"), retryable=True)
    return _parse_vizier_tsv(body)


def _vizier_mirror_holds_table(base: str, source: str, timeout_s: int) -> bool:
    key = (base, source)
    if key not in _vizier_mirror_serves:
        canary = VIZIER_CANARY_CONES.get(source)
        if canary is None:
            raise ArchiveAccessError(
                f"no canary position for VizieR table {source}: an empty answer cannot be told from a table the mirror does not hold",
                retryable=False,
            )
        _vizier_mirror_serves[key] = bool(_vizier_tsv_get(base, source, canary[0], canary[1], canary[2], timeout_s))
    return _vizier_mirror_serves[key]


def _vizier_tsv_cone_cached(
    *,
    source: str,
    ra: float,
    dec: float,
    radius_arcsec: float,
    archive: str,
    release: str,
    cache: RawCache,
    timeout_s: int = 15,
) -> tuple[list[dict[str, Any]], ManifestRecord, bool]:
    """Query VizieR asu-tsv across mirrors with RawCache provenance.

    An empty answer is accepted only from a mirror shown to hold the table (see `VIZIER_CANARY_CONES`).
    """
    query_desc = f"VIZIER_TSV {source} cone({ra:.6f}, {dec:+.6f}, {radius_arcsec:.2f} arcsec)"
    # "held-checked" keeps answers stored before the mirror check apart: an old cached empty list may have come from
    # a mirror that does not hold the table, so it is not reused.
    sig = hashlib.sha256(f"{'|'.join(VIZIER_TSV_URLS)}|held-checked|{query_desc}".encode("utf-8")).hexdigest()[:24]
    cached = cache.lookup(archive, release, sig)
    if cached is not None and not cached.offline_fixture:
        rows = json.loads(cache.read_bytes(cached).decode("utf-8"))
        return rows, cached, True

    errors: list[str] = []
    for base in VIZIER_TSV_URLS:
        try:
            rows = _vizier_tsv_get(base, source, ra, dec, radius_arcsec, timeout_s)
            if not rows and not _vizier_mirror_holds_table(base, source, timeout_s):
                errors.append(f"{base}: mirror returns no rows for {source} even at its canary position (table not held)")
                continue
            payload = json.dumps(rows, sort_keys=True).encode("utf-8")
            manifest = cache.put(
                archive=archive,
                release=release,
                request_signature=sig,
                query_text=query_desc,
                payload=payload,
                row_count=len(rows),
                offline_fixture=False,
            )
            return rows, manifest, False
        except Exception as exc:
            errors.append(f"{base}: {type(exc).__name__}: {exc}")

    raise ArchiveAccessError(
        f"VizieR TSV query for {source} failed across mirrors: {'; '.join(errors)}",
        retryable=True,
    )


def _row_to_star_dict(row: dict[str, Any], gaia_release: str = "dr3") -> dict[str, Any]:
    """Convert joined Gaia+AllWISE+2MASS TAP row into oddstar star dictionary."""
    sid = str(row["source_id"])
    ra = float(row["ra"])
    dec = float(row["dec"])
    gal_b = float(row.get("b", 30.0) if row.get("b") is not None else 30.0)
    plx = max(0.1, float(row["parallax"]))
    plx_err = max(1e-4, float(row.get("parallax_error") or (plx / max(1.0, float(row.get("parallax_over_error") or 20.0)))))
    plx_snr = float(row.get("parallax_over_error") or (plx / plx_err))
    dist_pc = 1000.0 / plx
    pmra = float(row.get("pmra") or 0.0)
    pmdec = float(row.get("pmdec") or 0.0)
    ruwe = float(row.get("ruwe") or 1.0)
    teff = float(row.get("teff_gspphot") or 5500.0)
    teff_source = "gspphot" if row.get("teff_gspphot") else "default_5500K"
    is_dr4 = str(gaia_release).lower() == gaia_dr4.RELEASE
    if is_dr4 and row.get("teff_gspphot"):
        # DR4: gaia_source.teff, from the table ap_origin names (gaia_dr4 module text)
        teff_source = f"gaia_dr4_{row.get('ap_origin') or 'unknown'}"
    logg = float(row.get("logg_gspphot") or 4.4)
    feh = float(row.get("mh_gspphot") or -0.5)
    # Reddening APPLIED to the star: Gaia GSP-Phot E(BP-RP) / 1.31 when present, else None (never a silent default).
    # Line-of-sight map values (ebv_sfd / ebv_planck) are not in this row; vetting enrichment adds them under
    # vetting_archive.dust, so they are left None here.
    ebv_gaia = row.get("ebpminrp_gspphot")
    ebv_star = max(0.0, float(ebv_gaia) / 1.31) if ebv_gaia is not None else None
    ebv_star_source = "gaia_gspphot" if ebv_star is not None else "missing"
    if is_dr4 and ebv_star is not None:
        ebv_star_source = f"gaia_dr4_{row.get('extinction_origin') or 'unknown'}"
    av = 3.1 * (ebv_star or 0.0)

    mags = {
        "G": float(row["phot_g_mean_mag"]),
        "BP": float(row["phot_bp_mean_mag"]),
        "RP": float(row["phot_rp_mean_mag"]),
        "J": float(row["j_m"]),
        "H": float(row["h_m"]),
        "Ks": float(row["ks_m"]),
        "W1": float(row["w1mpro"]),
        "W2": float(row["w2mpro"]),
        "W3": float(row["w3mpro"]),
        "W4": float(row["w4mpro"]),
    }

    # Handle AllWISE upper limits (where *mpro_error is None -> assign large uncertainty so chi reflects upper limit)
    mag_errs = {
        "G": 0.005,
        "BP": 0.010,
        "RP": 0.010,
        "J": float(row.get("j_msigcom") or 0.025),
        "H": float(row.get("h_msigcom") or 0.025),
        "Ks": float(row.get("ks_msigcom") or 0.025),
        "W1": float(row.get("w1mpro_error") or 0.03),
        "W2": float(row.get("w2mpro_error") or 0.03),
        "W3": float(row.get("w3mpro_error") or 0.50),
        "W4": float(row.get("w4mpro_error") or 1.50),
    }

    flux_mjy: dict[str, float] = {}
    flux_err_mjy: dict[str, float] = {}
    for band, mag in mags.items():
        flx = mag_to_flux_mjy(band, mag)
        ferr = mag_err_to_flux_err_mjy(flx, mag_errs[band])
        flux_mjy[band] = flx
        flux_err_mjy[band] = max(0.02, ferr)

    abs_g = mags["G"] - 5.0 * math.log10(max(1.0, dist_pc) / 10.0) - av * BAND_EXTINCTION_AV["G"]
    lum_lsun = 10.0 ** (-0.4 * (abs_g - 4.68))

    prop_ra, prop_dec = propagate_position(ra, dec, pmra, pmdec, 2016.0, 2010.2)
    ph_qual = str(row.get("ph_qual") or "AAAA")
    tmass_ph = str(row.get("tmass_ph_qual") or "AAA")

    # Only values present in the joined Gaia/AllWISE/2MASS row are recorded here. Anything that needs a further
    # archive query (W4 profile-fit chi2, frame counts, image centroids, background rms, neighbours, radio,
    # imaging, ephemerides, youth indicators, RV/NSS) is left ABSENT so vetting reports `not_evaluated` until
    # `enrich_star_live_for_vetting` records a successful query in `vetting_archive.query_status`.
    allwise_rec: dict[str, Any] = {
        "cc_flags": str(row.get("cc_flags") or "0000"),
        "ext_flg": int(row.get("ext_flag") or 0),
        "ph_qual": ph_qual,
    }
    if row.get("wise_ra") is not None and row.get("wise_dec") is not None:
        wise_ra = float(row["wise_ra"])
        wise_dec = float(row["wise_dec"])
        allwise_rec["ra_deg"] = wise_ra
        allwise_rec["dec_deg"] = wise_dec
        # AllWISE catalogue position (dominated by W1/W2), not a W3/W4 image centroid
        allwise_rec["centroid_offset_arcsec"] = angular_separation_arcsec(prop_ra, prop_dec, wise_ra, wise_dec)
        allwise_rec["centroid_source"] = "allwise_catalogue_position"
    if row.get("allwise_n_neighbours") is not None:
        allwise_rec["n_neighbours_gaia_xmatch"] = int(row["allwise_n_neighbours"])

    dr4_fields: dict[str, Any] = {}
    if is_dr4:
        # `ra`/`dec` of a DR4 row are already at 2016.0 (gaia_dr4.to_pipeline_row); the catalogue values are kept
        dr4_fields = {
            "gaia_dr3_source_id": None if row.get("dr3_source_id") is None else str(row["dr3_source_id"]),
            "gaia_ref_epoch_yr": row.get("ref_epoch"),
            "position_epoch_yr": gaia_dr4.PIPELINE_EPOCH_YR,
            "ra_deg_dr4": row.get("ra_dr4"),
            "dec_deg_dr4": row.get("dec_dr4"),
            "gaia_ap_origin": row.get("ap_origin"),
            "gaia_extinction_origin": row.get("extinction_origin"),
            "gaia_phot_variable_flag": row.get("phot_variable_flag"),
            "gaia_phot_variable_best_class": row.get("phot_variable_best_class"),
            "gaia_unreliable_astrometry": row.get("unreliable_astrometry"),
        }

    return {
        "source_id": sid,
        "name": gaia_dr4.designation(sid) if is_dr4 else f"Gaia DR3 {sid}",
        "gaia_release": gaia_release,
        **dr4_fields,
        "ra_deg": ra,
        "dec_deg": dec,
        "gal_b_deg": gal_b,
        "distance_pc": dist_pc,
        "parallax_mas": plx,
        "parallax_err_mas": plx_err,
        "parallax_snr": plx_snr,
        "pmra_mas_yr": pmra,
        "pmdec_mas_yr": pmdec,
        "ruwe": ruwe,
        "teff_k": teff,
        "teff_k_source": teff_source,
        "teff_spec_k": teff,
        "logg": logg,
        "feh": feh,
        "luminosity_lsun": lum_lsun,
        "abs_g_mag": abs_g,
        "ebv_star": ebv_star,
        "ebv_star_source": ebv_star_source,
        "abs_g_extinction_applied": ebv_star is not None,
        "ebv_sfd": None,
        "ebv_planck": None,
        "mags": mags,
        "mag_errs": mag_errs,
        "flux_mjy": flux_mjy,
        "flux_err_mjy": flux_err_mjy,
        "v_tan_kms": 4.74047 * math.hypot(pmra, pmdec) / plx,
        "allwise_designation": str(row.get("wise_designation") or ""),
        "allwise": allwise_rec,
        "wise_single_frames_w4_mjy": [],
        "neowise": {"mjd": [], "w1_mjy": [], "w2_mjy": [], "w1_err_mjy": [], "w2_err_mjy": []},
        "lightcurves": {"tess_time_btjd": [], "tess_flux_qlp": [], "tess_flux_tesscut": [], "ztf_time_mjd": [], "ztf_flux": []},
        "vetting_archive": {
            "second_instrument_ir": None,
            "query_status": {},
        },
        "spectra": {},
        "vanishing_data": {},
        # Set only by a successful SIMBAD lookup (query_status["simbad"] == "ok"); None = not looked up or no entry
        "simbad_type": None,
        "known_in_literature": False,
        "2mass_clean": all(c in "ABCD" for c in tmass_ph[:3]),
        "live_enriched": False,
    }


def _select_columns_sql() -> str:
    return """
      g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.parallax_over_error,
      g.pmra, g.pmdec, g.ruwe, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
      g.teff_gspphot, g.logg_gspphot, g.mh_gspphot, g.ebpminrp_gspphot, g.random_index,
      aw.designation AS wise_designation,
      aw.w1mpro, aw.w1mpro_error, aw.w2mpro, aw.w2mpro_error,
      aw.w3mpro, aw.w3mpro_error, aw.w4mpro, aw.w4mpro_error,
      aw.cc_flags, aw.ext_flag, aw.ph_qual, aw.ra AS wise_ra, aw.dec AS wise_dec,
      awn.number_of_neighbours AS allwise_n_neighbours,
      tm.j_m, tm.j_msigcom, tm.h_m, tm.h_msigcom, tm.ks_m, tm.ks_msigcom, tm.ph_qual AS tmass_ph_qual
    """


def _join_and_phot_cuts_sql() -> str:
    return """
    FROM gaiadr3.gaia_source AS g
    JOIN gaiadr3.allwise_best_neighbour AS awn ON g.source_id = awn.source_id
    JOIN gaiadr1.allwise_original_valid AS aw ON awn.allwise_oid = aw.allwise_oid
    JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tmn ON g.source_id = tmn.source_id
    JOIN gaiadr3.tmass_psc_xsc_join AS tmj ON tmn.clean_tmass_psc_xsc_oid = tmj.clean_tmass_psc_xsc_oid
    JOIN gaiadr1.tmass_original_valid AS tm ON tmj.original_psc_source_id = tm.designation
    """


def _phot_quality_where_sql(cfg: PipelineConfig) -> str:
    """Unique Gaia-AllWISE / Gaia-2MASS matches and measured photometry (numbers from `live_ingestion`)."""
    li = cfg.live_ingestion
    return f"""
      AND awn.number_of_neighbours = {int(li.allwise_number_of_neighbours)}
      AND awn.number_of_mates = {int(li.allwise_number_of_mates)}
      AND tmn.number_of_neighbours = {int(li.tmass_number_of_neighbours)}
      AND tmn.number_of_mates = {int(li.tmass_number_of_mates)}
      AND aw.w1mpro_error IS NOT NULL
      AND aw.w2mpro_error IS NOT NULL
      AND aw.w3mpro_error IS NOT NULL
      AND tm.j_msigcom IS NOT NULL
      AND tm.h_msigcom IS NOT NULL
      AND tm.ks_msigcom IS NOT NULL
    """


# The ESA sync service returns at most this many rows and gives no error when it stops there (seen live on
# 2026-11-17: the bulge region index came back with exactly 50,000 rows). An answer this long is not the whole region.
GAIA_SYNC_ROW_CAP = 50_000
# Key-range slices: rows per page (well under the cap), where each key starts and ends, and the first slice width.
# source_id packs a HEALPix level-12 pixel into its high bits, so a source_id range is a patch of sky.
SLICE_PAGE_ROWS = 1000
SLICE_MAX_NARROWINGS = 6
SLICE_KEYS: dict[str, dict[str, int]] = {
    "random_index": {"max": 2**33, "initial_width": 1_000_000},
    "source_id": {"max": 2**63 - 1, "initial_width": 2**52},
}


def _fetch_live_sliced(
    *,
    where_gaia: str,
    key: str,
    reg: str,
    n_lim: int,
    after_key: int | None,
    cfg: PipelineConfig,
    cache: RawCache,
    exclude_dr3_ids: frozenset[str] | None = None,
) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """The first `n_lim` stars by `key` (after `after_key`) that pass the region and photometry cuts, read in slices.

    This is the same sample the single-shot `SELECT TOP n ... ORDER BY g.<key>` defines, built without asking the
    archive to sort the whole region: each query covers one range `lo < g.<key> <= hi`, sorted and limited to one
    page. A full page means the range may hold more, so the next query starts after the last key returned; a short
    page means the range is done. Everything below the current `lo` is therefore complete at every step, and the
    answer does not depend on how the ranges were cut. A range that fails (the archive times out) is retried
    narrower; a range that returns little is followed by a wider one.
    """
    spec = SLICE_KEYS[key]
    key_max = int(spec["max"])
    width = int(spec["initial_width"])
    lo = int(after_key) if after_key is not None else -1
    rows_all: list[dict[str, Any]] = []
    manifests: list[ManifestRecord] = []
    narrowings = 0
    dr4 = gaia_dr4.is_dr4(cfg)
    while len(rows_all) < n_lim and lo < key_max:
        hi = min(lo + width, key_max)
        if dr4:
            # Under DR4 a slice lists the region's stars in the range (one page, sorted); their catalogue rows and
            # the cross-match cuts come from gaia_dr4.joined_rows. A full page of listed stars means the range may
            # hold more, exactly as below.
            list_query = " ".join(
                f"""SELECT TOP {SLICE_PAGE_ROWS} g.source_id, g.{key} FROM {gaia_dr4.SCHEMA}.gaia_source AS g
                    WHERE {gaia_dr4.region_where(where_gaia)} AND g.{key} > {lo} AND g.{key} <= {hi}
                    ORDER BY g.{key} ASC""".split()
            )
            try:
                listed, man, _ = _tap_query_cached(
                    urls=GAIA_TAP_URLS, query=list_query, archive="gaia", release=f"{cfg.gaia.release}_{reg}_slice", cache=cache,
                    timeout_s=90, busy_waits_s=(),
                )
            except ArchiveAccessError:
                if narrowings >= SLICE_MAX_NARROWINGS or width <= 1:
                    raise
                narrowings += 1
                width = max(1, width // 4)
                continue
            manifests.append(man)
            j_rows, j_mans = gaia_dr4.joined_rows([r["source_id"] for r in listed], cfg, cache)
            manifests.extend(j_mans)
            rows_all.extend(_without_dr3_ids(j_rows, exclude_dr3_ids))
            if len(listed) >= SLICE_PAGE_ROWS:
                lo = max(int(r[key]) for r in listed)
            else:
                lo = hi
                if len(listed) < SLICE_PAGE_ROWS // 4:
                    width *= 2
            continue
        query = " ".join(
            f"""
            SELECT TOP {SLICE_PAGE_ROWS} {_select_columns_sql()}
            {_join_and_phot_cuts_sql()}
            WHERE {where_gaia}
            AND g.{key} > {lo} AND g.{key} <= {hi}
            {_phot_quality_where_sql(cfg)}
            ORDER BY g.{key} ASC
            """.split()
        )
        try:
            rows, man, _ = _tap_query_cached(
                urls=GAIA_TAP_URLS, query=query, archive="gaia", release=f"{cfg.gaia.release}_{reg}_slice", cache=cache, timeout_s=90,
            )
        except ArchiveAccessError:
            if narrowings >= SLICE_MAX_NARROWINGS or width <= 1:
                raise
            narrowings += 1
            width = max(1, width // 4)
            continue
        manifests.append(man)
        rows_all.extend(rows)
        if len(rows) >= SLICE_PAGE_ROWS:
            lo = max(int(r[key]) for r in rows)
        else:
            lo = hi
            if len(rows) < SLICE_PAGE_ROWS // 4:
                width *= 2
    rows_all.sort(key=lambda r: int(r[key]))
    return rows_all[:n_lim], manifests


def _fetch_live_two_stage(
    *,
    base_where_gaia: str,
    reg: str,
    n_lim: int,
    after_random_index: int | None,
    cfg: PipelineConfig,
    cache: RawCache,
    exclude_dr3_ids: frozenset[str] | None = None,
    progress: Any = None,
) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """Two-stage Gaia-index -> AllWISE/2MASS batch join for paginated live queries.

    The index lists the whole region, which only works while the region is smaller than the archive's row cap.
    An index at the cap is truncated to an arbitrary part of the region, so it is not used: the sample is then read
    in `random_index` slices instead, which gives the stars the untruncated index would have given.
    """
    dr4 = gaia_dr4.is_dr4(cfg)
    idx_query = gaia_dr4.index_query(base_where_gaia) if dr4 else " ".join(
        f"SELECT g.source_id, g.random_index FROM gaiadr3.gaia_source AS g WHERE {base_where_gaia}".split()
    )
    idx_sig = _tap_signature(GAIA_TAP_URLS, idx_query)
    idx_release = f"{cfg.gaia.release}_{reg}_index"
    # A list read from the release files (gaia_dr4_region) is the whole region whatever its length
    idx_whole = False
    bulk_idx = None
    if dr4 and cache.lookup("gaia", idx_release, idx_sig) is None:
        from oddstar.io import gaia_dr4_region

        # Stored before any service is asked: the region catalogue read from the DR4 release files
        bulk_idx = gaia_dr4_region.region_index(reg, cfg, cache, build=False)
    if bulk_idx is not None:
        (idx_rows, idx_man), idx_whole = bulk_idx, True
    else:
        try:
            idx_rows, idx_man, _ = _tap_query_cached(
                urls=GAIA_TAP_URLS,
                query=idx_query,
                archive="gaia",
                release=idx_release,
                cache=cache,
                timeout_s=90,
                **({"busy_waits_s": ()} if dr4 else {}),
            )
        except ArchiveAccessError:
            from oddstar.io import mirror_sample

            if dr4 and not mirror_sample.mirror_answers(base_where_gaia, reg, cfg, cache):
                # No Gaia TAP service at all: read the region from the release files on ESA's download server
                from oddstar.io import gaia_dr4_region

                built = gaia_dr4_region.region_index(
                    reg, cfg, cache, progress=progress or (lambda msg: print(msg, file=sys.stderr, flush=True)))
                assert built is not None
                (idx_rows, idx_man), idx_whole = built, True
            else:
                # ESA closed and no mirror answered the whole-region query in time: read the same list from a mirror
                # in patches of sky and store it as this index, so the next call reads one stored answer.
                idx_rows, stored, _ = mirror_sample.region_index_from_mirror(
                    where_gaia=base_where_gaia, reg=reg, cfg=cfg, cache=cache,
                    store_as_signature=idx_sig, store_query_text=idx_query,
                )
                assert stored is not None
                idx_man = stored
    if len(idx_rows) >= GAIA_SYNC_ROW_CAP and not idx_whole:
        rows, mans = _fetch_live_sliced(
            where_gaia=base_where_gaia, key="random_index", reg=reg, n_lim=n_lim, after_key=after_random_index, cfg=cfg, cache=cache,
            exclude_dr3_ids=exclude_dr3_ids,
        )
        return rows, [idx_man, *mans]
    ordered = sorted(idx_rows, key=lambda r: int(r["random_index"]))
    if after_random_index is not None:
        ordered = [r for r in ordered if int(r["random_index"]) > int(after_random_index)]

    manifests: list[ManifestRecord] = [idx_man]
    matched_rows: list[dict[str, Any]] = []
    pos = 0
    while pos < len(ordered) and len(matched_rows) < n_lim:
        remaining_needed = n_lim - len(matched_rows)
        chunk_size = min(500, max(100, int(remaining_needed * 1.8)))
        chunk = ordered[pos : pos + chunk_size]
        pos += len(chunk)
        id_csv = ",".join(str(int(r["source_id"])) for r in chunk)
        batch_query = " ".join(
            f"""
            SELECT {_select_columns_sql()}
            {_join_and_phot_cuts_sql()}
            WHERE g.source_id IN ({id_csv})
            {_phot_quality_where_sql(cfg)}
            ORDER BY g.random_index ASC
            """.split()
        )
        try:
            if dr4:
                # DR4 has no AllWISE/2MASS cross-match tables to join: the rows are put together in gaia_dr4
                raise ArchiveAccessError("no single join under Gaia DR4", retryable=False)
            b_rows, b_man, _ = _tap_query_cached(
                urls=GAIA_TAP_URLS,
                query=batch_query,
                archive="gaia",
                release=f"{cfg.gaia.release}_{reg}_batch",
                cache=cache,
                timeout_s=60,
                busy_waits_s=(),  # a busy ESA queue is not waited for: the mirror route below gives the same rows
            )
            manifests.append(b_man)
        except ArchiveAccessError:
            # Only ESA holds the AllWISE/2MASS tables this join reads. Same stars, same cuts, from a Gaia mirror
            # (cross-match tables) and IRSA (the two catalogues).
            from oddstar.io import mirror_sample

            b_rows, b_mans = mirror_sample.joined_rows_from_mirror([r["source_id"] for r in chunk], cfg, cache)
            manifests.extend(b_mans)
        matched_rows.extend(_without_dr3_ids(b_rows, exclude_dr3_ids))

    matched_rows.sort(key=lambda r: int(r["random_index"]))
    return matched_rows[:n_lim], manifests


def _without_dr3_ids(rows: list[dict[str, Any]], exclude_dr3_ids: frozenset[str] | None) -> list[dict[str, Any]]:
    """Rows whose DR3 number (`dr3_source_id`, set under Gaia DR4) is not in `exclude_dr3_ids`."""
    if not exclude_dr3_ids:
        return rows
    return [r for r in rows if str(r.get("dr3_source_id")) not in exclude_dr3_ids]


def _region_where_sql(reg: str, cfg: PipelineConfig) -> str:
    """Gaia WHERE clause of a live region preset; every number comes from `live_ingestion.regions.<reg>`.

    4.74047 converts mas/yr / mas to km/s (unit conversion, not a cut). Floats render with `repr`, so the query text
    (and therefore the raw-cache signature) is identical to the text used before the cuts moved to config.
    """
    c = {k: float(v) for k, v in cfg.live_ingestion.regions[reg].items()}
    vtan = "4.74047 * SQRT(g.pmra * g.pmra + g.pmdec * g.pmdec) / g.parallax"
    if reg == "halo":
        # All-sky Galactic Halo: high |b|, metal-poor, high v_tan, randomized over the whole sky
        return f"""
          g.parallax_over_error > {c['min_parallax_over_error']!r}
          AND g.parallax BETWEEN {c['parallax_min_mas']!r} AND {c['parallax_max_mas']!r}
          AND g.ruwe < {c['max_ruwe']!r}
          AND ABS(g.b) > {c['min_abs_b_deg']!r}
          AND g.phot_g_mean_mag BETWEEN {c['g_mag_min']!r} AND {c['g_mag_max']!r}
          AND g.teff_gspphot BETWEEN {c['teff_min_k']!r} AND {c['teff_max_k']!r}
          AND g.mh_gspphot < {c['max_mh_gspphot']!r}
          AND {vtan} > {c['min_vtan_kms']!r}
        """
    if reg == "bulge":
        # Galactic Bulge window around l ~ 0 deg at bulge distances
        return f"""
          (g.l <= {c['gal_l_half_width_deg']!r} OR g.l >= {360.0 - c['gal_l_half_width_deg']!r})
          AND ABS(g.b) BETWEEN {c['abs_b_min_deg']!r} AND {c['abs_b_max_deg']!r}
          AND g.parallax BETWEEN {c['parallax_min_mas']!r} AND {c['parallax_max_mas']!r}
          AND g.parallax_over_error > {c['min_parallax_over_error']!r}
          AND g.ruwe < {c['max_ruwe']!r}
          AND g.phot_g_mean_mag BETWEEN {c['g_mag_min']!r} AND {c['g_mag_max']!r}
          AND g.teff_gspphot BETWEEN {c['teff_min_k']!r} AND {c['teff_max_k']!r}
        """
    # Legacy local high-velocity cut
    return f"""
          g.parallax_over_error > {c['min_parallax_over_error']!r}
          AND g.parallax BETWEEN {c['parallax_min_mas']!r} AND {c['parallax_max_mas']!r}
          AND g.ruwe < {c['max_ruwe']!r}
          AND ABS(g.b) > {c['min_abs_b_deg']!r}
          AND g.phot_g_mean_mag BETWEEN {c['g_mag_min']!r} AND {c['g_mag_max']!r}
          AND g.teff_gspphot BETWEEN {c['teff_min_k']!r} AND {c['teff_max_k']!r}
          AND {vtan} > {c['min_vtan_kms']!r}
        """


def fetch_live_halo_bulge_sample(
    cfg: PipelineConfig,
    cache: RawCache,
    *,
    limit: int = 300,
    region: str = "halo",
    after_random_index: int | None = None,
    exclude_dr3_ids: frozenset[str] | None = None,
) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """Fetch a real sample of old Galactic Halo, Galactic Bulge, or local high-PM stars from Gaia (DR3 or DR4).

    `exclude_dr3_ids` (Gaia DR4 only) leaves out stars whose DR3 number is in the set: the stars already searched
    under DR3, whose order in the DR4 `random_index` is a new one. The sample is then the first `limit` stars that
    pass the cuts and are not in the set.
    """
    n_lim = max(10, min(2000, int(limit)))
    reg = region.lower().strip()
    extra_cursor = f" AND g.random_index > {int(after_random_index)}" if after_random_index is not None else ""

    if reg not in {"halo", "bulge", "local"}:
        raise ArchiveAccessError(f"Unsupported live region '{region}'; expected 'halo', 'bulge', or 'local'", retryable=False)
    base_where_gaia = _region_where_sql(reg, cfg)
    if reg in {"halo", "bulge"}:
        where_region = f"{base_where_gaia} {extra_cursor}"
        order_clause = "ORDER BY g.random_index ASC"
    else:
        where_region = base_where_gaia
        order_clause = "ORDER BY g.source_id ASC"

    if gaia_dr4.is_dr4(cfg):
        # No single join exists under DR4 (no AllWISE/2MASS cross-match tables): list the region, then put the
        # rows together. Same sample definition: the first `n_lim` stars by random_index (halo, bulge) or by
        # source_id (local) that pass the region and cross-match cuts.
        if reg in {"halo", "bulge"}:
            rows, mans = _fetch_live_two_stage(base_where_gaia=base_where_gaia, reg=reg, n_lim=n_lim,
                                               after_random_index=after_random_index, cfg=cfg, cache=cache,
                                               exclude_dr3_ids=exclude_dr3_ids)
        else:
            rows, mans = _fetch_live_sliced(where_gaia=base_where_gaia, key="source_id", reg=reg, n_lim=n_lim, after_key=None,
                                            cfg=cfg, cache=cache, exclude_dr3_ids=exclude_dr3_ids)
        return [_row_to_star_dict(r, gaia_release=cfg.gaia.release) for r in rows], mans

    # If a two-stage Gaia index is already cached for paginated queries, use it directly without a 60s sync timeout.
    if reg in {"halo", "bulge"} and after_random_index is not None:
        idx_query = " ".join(
            f"SELECT g.source_id, g.random_index FROM gaiadr3.gaia_source AS g WHERE {base_where_gaia}".split()
        )
        idx_sig = _tap_signature(GAIA_TAP_URLS, idx_query)
        cached_idx = cache.lookup("gaia", f"{cfg.gaia.release}_{reg}_index", idx_sig)
        if cached_idx is not None and not cached_idx.offline_fixture:
            rows, mans = _fetch_live_two_stage(
                base_where_gaia=base_where_gaia,
                reg=reg,
                n_lim=n_lim,
                after_random_index=after_random_index,
                cfg=cfg,
                cache=cache,
            )
            stars = [_row_to_star_dict(r, gaia_release=cfg.gaia.release) for r in rows]
            return stars, mans

    query = f"""
    SELECT TOP {n_lim}
      {_select_columns_sql()}
    {_join_and_phot_cuts_sql()}
    WHERE {where_region}
    {_phot_quality_where_sql(cfg)}
    {order_clause}
    """
    if reg in {"halo", "bulge"}:
        # The single-shot join over the whole region timed out server-side (HTTP 408 after about a minute) on every
        # live attempt on 2026-11-17, and a failure is never cached, so each run paid for it again. A stored
        # single-shot answer from an earlier run is still used; otherwise go straight to the index + batch-join
        # route, which returns the same stars (first `n_lim` by random_index that pass the same cuts).
        one_sig = _tap_signature(GAIA_TAP_URLS, " ".join(query.split()))
        cached_one = cache.lookup("gaia", f"{cfg.gaia.release}_{reg}", one_sig)
        if cached_one is None or cached_one.offline_fixture:
            rows, mans = _fetch_live_two_stage(
                base_where_gaia=base_where_gaia,
                reg=reg,
                n_lim=n_lim,
                after_random_index=after_random_index,
                cfg=cfg,
                cache=cache,
            )
            return [_row_to_star_dict(r, gaia_release=cfg.gaia.release) for r in rows], mans
    else:
        # The local cut has no random-index paging: its sample is the first `n_lim` stars by source_id. The
        # single-shot form of that also timed out live (HTTP 408 after about a minute, 2026-11-17), and no mirror
        # holds the AllWISE/2MASS original tables. A stored single-shot answer is still used; otherwise the same
        # stars are read in source_id slices.
        one_sig = _tap_signature(GAIA_TAP_URLS, " ".join(query.split()))
        cached_one = cache.lookup("gaia", f"{cfg.gaia.release}_{reg}", one_sig)
        if cached_one is None or cached_one.offline_fixture:
            rows, mans = _fetch_live_sliced(
                where_gaia=base_where_gaia, key="source_id", reg=reg, n_lim=n_lim, after_key=None, cfg=cfg, cache=cache,
            )
            return [_row_to_star_dict(r, gaia_release=cfg.gaia.release) for r in rows], mans
    try:
        rows, man, _ = _tap_query_cached(
            urls=GAIA_TAP_URLS,
            query=" ".join(query.split()),
            archive="gaia",
            release=f"{cfg.gaia.release}_{reg}",
            cache=cache,
            timeout_s=90,
        )
        stars = [_row_to_star_dict(r, gaia_release=cfg.gaia.release) for r in rows]
        return stars, [man]
    except ArchiveAccessError:
        if reg not in {"halo", "bulge"}:
            raise
        rows, mans = _fetch_live_two_stage(
            base_where_gaia=base_where_gaia,
            reg=reg,
            n_lim=n_lim,
            after_random_index=after_random_index,
            cfg=cfg,
            cache=cache,
        )
        stars = [_row_to_star_dict(r, gaia_release=cfg.gaia.release) for r in rows]
        return stars, mans


def fetch_gaia_astrometry(source_ids: list[str], cfg: PipelineConfig, cache: RawCache, *, sleep: Any = None,
                          chunk: int = 200) -> dict[str, dict[str, Any]]:
    """Position, proper motion and G magnitude of Gaia sources by id: {id: {ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, g_mag}}.

    For commands that follow up a star of an earlier run whose search output did not record positions. An id Gaia
    does not hold is absent from the answer; an id that is not a number is not asked.
    """
    ids = sorted({str(s).replace("Gaia DR3 ", "").replace("Gaia DR4 ", "").strip() for s in source_ids})
    ids = [i for i in ids if i.isdigit()]
    out: dict[str, dict[str, Any]] = {}
    if gaia_dr4.is_dr4(cfg):
        # DR4 numbers; positions come back at 2016.0 like every position the pipeline holds
        d4_rows, _ = gaia_dr4.source_rows(ids, cfg, cache, chunk=chunk, sleep=sleep)
        for d4_id, r in d4_rows.items():
            if r.get("ra") is None or r.get("dec") is None:
                continue
            out[str(d4_id)] = {
                "source_id": str(d4_id), "ra_deg": float(r["ra"]), "dec_deg": float(r["dec"]),
                "pmra_mas_yr": float(r.get("pmra") or 0.0), "pmdec_mas_yr": float(r.get("pmdec") or 0.0),
                "g_mag": _safe_float(r.get("phot_g_mean_mag")),
            }
        return out
    for start in range(0, len(ids), chunk):
        part = ids[start:start + chunk]
        query = ("SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source "
                 f"WHERE source_id IN ({', '.join(part)})")
        rows, _, _ = _tap_query_cached(urls=GAIA_TAP_URLS, query=query, archive="gaia", release=cfg.gaia.release, cache=cache,
                                       timeout_s=45, sleep=sleep)
        for r in rows:
            if r.get("ra") is None or r.get("dec") is None:
                continue
            out[str(r["source_id"])] = {
                "source_id": str(r["source_id"]), "ra_deg": float(r["ra"]), "dec_deg": float(r["dec"]),
                "pmra_mas_yr": float(r.get("pmra") or 0.0), "pmdec_mas_yr": float(r.get("pmdec") or 0.0),
                "g_mag": _safe_float(r.get("phot_g_mean_mag")),
            }
    return out


def fetch_single_star_live(
    source_id: str,
    cfg: PipelineConfig,
    cache: RawCache,
) -> tuple[dict[str, Any], list[ManifestRecord]]:
    """Fetch a single real star from ESA Gaia + 2MASS + AllWISE (with mirror fallback) and enrich for vetting."""
    clean = source_id.replace("Gaia DR3 ", "").replace("Gaia DR4 ", "").strip()
    if gaia_dr4.is_dr4(cfg):
        mans = []
        if source_id.strip().startswith("Gaia DR3 "):
            # A star named by its DR3 number: its DR4 number is the source that names it as its probable match
            links, mans = gaia_dr4.dr4_ids([clean], cfg, cache)
            if int(clean) not in links:
                raise ArchiveAccessError(f"Gaia DR3 {clean} is the probable match of no Gaia DR4 source", retryable=False)
            clean = str(links[int(clean)])
        rows, j_mans = gaia_dr4.joined_rows([clean], cfg, cache)
        if not rows:
            raise ArchiveAccessError(f"Gaia DR4 {clean} not found with a DR3 match and unique AllWISE+2MASS match", retryable=False)
        star = _row_to_star_dict(rows[0], gaia_release=cfg.gaia.release)
        enriched, extra_mans = enrich_star_live_for_vetting(star, cfg, cache)
        return enriched, [*mans, *j_mans, *extra_mans]
    query = f"""
    SELECT TOP 1
      g.source_id, g.ra, g.dec, g.b, g.parallax, g.parallax_error, g.parallax_over_error,
      g.pmra, g.pmdec, g.ruwe, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
      g.teff_gspphot, g.logg_gspphot, g.mh_gspphot, g.ebpminrp_gspphot,
      aw.designation AS wise_designation,
      aw.w1mpro, aw.w1mpro_error, aw.w2mpro, aw.w2mpro_error,
      aw.w3mpro, aw.w3mpro_error, aw.w4mpro, aw.w4mpro_error,
      aw.cc_flags, aw.ext_flag, aw.ph_qual, aw.ra AS wise_ra, aw.dec AS wise_dec,
      awn.number_of_neighbours AS allwise_n_neighbours,
      tm.j_m, tm.j_msigcom, tm.h_m, tm.h_msigcom, tm.ks_m, tm.ks_msigcom, tm.ph_qual AS tmass_ph_qual
    FROM gaiadr3.gaia_source AS g
    JOIN gaiadr3.allwise_best_neighbour AS awn ON g.source_id = awn.source_id
    JOIN gaiadr1.allwise_original_valid AS aw ON awn.allwise_oid = aw.allwise_oid
    JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tmn ON g.source_id = tmn.source_id
    JOIN gaiadr3.tmass_psc_xsc_join AS tmj ON tmn.clean_tmass_psc_xsc_oid = tmj.clean_tmass_psc_xsc_oid
    JOIN gaiadr1.tmass_original_valid AS tm ON tmj.original_psc_source_id = tm.designation
    WHERE g.source_id = {clean}
    """
    try:
        rows, man, _ = _tap_query_cached(
            urls=GAIA_TAP_URLS,
            query=" ".join(query.split()),
            archive="gaia",
            release=cfg.gaia.release,
            cache=cache,
            timeout_s=45,
            # No wait on a busy ESA queue: the mirror route below gives the same row. On 2026-12-02, the day Gaia
            # DR4 opened, the queue stayed full and each star waited the thirteen minutes of TAP_BUSY_WAITS_S first.
            busy_waits_s=(),
        )
        mans = [man]
    except ArchiveAccessError:
        # ESA closed or busy: the same row from a Gaia mirror and IRSA (the single-star form has no uniqueness cut,
        # so a star the sample cuts drop is still not found here, and is reported as such below)
        from oddstar.io import mirror_sample

        rows, mans = mirror_sample.joined_rows_from_mirror([clean], cfg, cache)
    if not rows:
        raise ArchiveAccessError(f"Gaia DR3 {clean} not found with unique AllWISE+2MASS match", retryable=False)
    star = _row_to_star_dict(rows[0], gaia_release=cfg.gaia.release)
    enriched, extra_mans = enrich_star_live_for_vetting(star, cfg, cache)
    return enriched, [*mans, *extra_mans]


def _safe_float(val: Any) -> float | None:
    if val is None:
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    if math.isnan(f) or f <= -900.0:
        return None
    return f


def _enrich_optical_timeseries(out: dict[str, Any], cache: RawCache, cfg: PipelineConfig | None = None) -> list[ManifestRecord]:
    """Attach the vetting-only optical time series: TESS QLP/TESScut pairs (with background and centroid series),
    Gaia neighbours inside the TESS aperture, SkyBoT queries at flagged TESS event times, and ZTF + ASAS-SN
    seasonal photometry.

    Every fetch records its outcome so checks can tell no coverage from a failed query: survey summaries carry
    `status` in {ok, no_coverage, query_failed, client_unavailable} plus `query_log`; TESS sets
    `lightcurves.tess_status`/`tess_query_log`; the Gaia cone sets `lightcurves.tess_neighbours.status`; SkyBoT
    sets `lightcurves.sso_queries.status`. Only archive/network/parse errors are caught (by type, recorded);
    programming errors propagate.
    """
    import zipfile

    from oddstar.io.optical_timeseries import query_sso_at_events

    # Archive, network and payload-parsing failures. AttributeError/TypeError cover malformed or stubbed HTTP responses
    # and third-party client payloads; they are recorded as query_failed with their type in the note, never silent.
    _OPTICAL_FETCH_ERRORS = (ArchiveAccessError, requests.RequestException, ValueError, KeyError, OSError, zipfile.BadZipFile,
                             StopIteration, AttributeError, TypeError)

    ra = float(out["ra_deg"])
    dec = float(out["dec_deg"])
    pmra = float(out.get("pmra_mas_yr", 0.0) or 0.0)
    pmdec = float(out.get("pmdec_mas_yr", 0.0) or 0.0)
    sid = str(out["source_id"])
    lc = out.setdefault("lightcurves", {})
    surveys: dict[str, Any] = {}
    manifests: list[ManifestRecord] = []

    def _failed(survey: str, exc: BaseException) -> dict[str, Any]:
        return {"survey": survey, "n_epochs": 0, "status": "query_failed", "query_log": [f"{type(exc).__name__}: {str(exc)[:240]}"]}

    try:
        ztf, m = fetch_ztf_lightcurve(ra=ra, dec=dec, pmra=pmra, pmdec=pmdec, cache=cache)
        manifests.extend(m)
        surveys["ztf"] = ztf if ztf is not None else {"survey": "ZTF", "n_epochs": 0, "status": "query_failed", "query_log": ["no summary returned"]}
    except _OPTICAL_FETCH_ERRORS as exc:
        surveys["ztf"] = _failed("ZTF", exc)
    try:
        asn, m = fetch_asassn_lightcurve(ra=ra, dec=dec, pmra=pmra, pmdec=pmdec, cache=cache)
        manifests.extend(m)
        surveys["asassn"] = asn if asn is not None else {
            "survey": "ASAS-SN", "n_epochs": 0, "status": "client_unavailable",
            "query_log": ["pyasassn (pip package 'skypatrol') not installed"],
        }
    except _OPTICAL_FETCH_ERRORS as exc:
        surveys["asassn"] = _failed("ASAS-SN", exc)
    lc["optical_surveys"] = surveys

    # Gaia DR3 sources inside the TESS aperture region (vetting.tess_neighbour_radius_px TESS pixels) for neighbour_signal
    neighbours: list[dict[str, Any]] = []
    if cfg is not None:
        radius_arcsec = float(cfg.vetting["tess_neighbour_radius_px"]) * float(cfg.vetting["tess_pixel_arcsec"])
        nb_info: dict[str, Any] = {"radius_arcsec": radius_arcsec, "sources": [], "status": "ok", "query_log": []}
        try:
            q_tn = (
                f"SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, phot_rp_mean_mag "
                f"FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_arcsec / 3600.0:.6f}))"
            )
            if gaia_dr4.is_dr4(cfg):
                tn_rows, m_tns = gaia_dr4.cone_rows(ra, dec, radius_arcsec, ("phot_g_mean_mag", "phot_rp_mean_mag"), cfg, cache,
                                                    pmra=pmra, pmdec=pmdec, timeout_s=25)
                manifests.extend(m_tns)
            else:
                tn_rows, m_tn, _ = _tap_query_cached(urls=GAIA_TAP_URLS, query=q_tn, archive="gaia", release=cfg.gaia.release, cache=cache, timeout_s=25)
                manifests.append(m_tn)
            t_rp = next((_safe_float(r.get("phot_rp_mean_mag")) for r in tn_rows if str(r.get("source_id")) == sid), None)
            if t_rp is None:
                t_rp = _safe_float((out.get("mags") or {}).get("RP"))
            for r in tn_rows:
                if str(r.get("source_id")) == sid:
                    continue
                n_ra, n_dec, rp = _safe_float(r.get("ra")), _safe_float(r.get("dec")), _safe_float(r.get("phot_rp_mean_mag"))
                if n_ra is None or n_dec is None:
                    continue
                ratio = None if (rp is None or t_rp is None) else round(10 ** (-0.4 * (rp - t_rp)), 5)
                neighbours.append({"id": f"Gaia {str(cfg.gaia.release).upper()} {r['source_id']}", "ra_deg": n_ra, "dec_deg": n_dec,
                                   "pmra": _safe_float(r.get("pmra")) or 0.0, "pmdec": _safe_float(r.get("pmdec")) or 0.0,
                                   "sep_arcsec": round(angular_separation_arcsec(ra, dec, n_ra, n_dec), 2),
                                   "g_mag": _safe_float(r.get("phot_g_mean_mag")), "rp_mag": rp, "flux_ratio": ratio})
            nb_info["sources"] = sorted(neighbours, key=lambda x: x["sep_arcsec"])
            nb_info["query_log"].append(f"ok ({len(neighbours)} sources)")
        except _OPTICAL_FETCH_ERRORS as exc:
            nb_info.update({"status": "query_failed", "query_log": [f"{type(exc).__name__}: {str(exc)[:240]}"]})
        lc["tess_neighbours"] = nb_info

    try:
        tess, m = fetch_tess_pipeline_pair(ra=ra, dec=dec, pmra=pmra, pmdec=pmdec, gaia_id=sid, cache=cache, neighbours=neighbours)
        manifests.extend(m)
        if tess is not None:
            lc["tess_tic_id"] = tess.get("tic_id")
            lc["tess_sectors"] = tess.get("sectors", [])
            lc["tess_query_log"] = tess.get("query_log", [])
            lc["tess_status"] = tess.get("status", "ok")
    except _OPTICAL_FETCH_ERRORS as exc:
        lc["tess_status"] = "query_failed"
        lc["tess_query_log"] = [f"{type(exc).__name__}: {str(exc)[:240]}"]

    # SkyBoT at the flagged TESS event times (deepest coincident bin per sector above optical_dips.min_dip_depth_frac)
    if cfg is not None and lc.get("tess_sectors"):
        from oddstar.vet.lc_checks import tess_dip_events

        events, _ = tess_dip_events(lc, cfg)
        if events:
            radius = float(cfg.vetting["sso_tess_radius_px"]) * float(cfg.vetting["tess_pixel_arcsec"])
            sso, m = query_sso_at_events(events, ra=ra, dec=dec, pmra=pmra, pmdec=pmdec, radius_arcsec=radius, cache=cache)
            manifests.extend(m)
            sts = {e["status"] for e in sso["events"]}
            sso["status"] = "ok" if sts == {"ok"} else ("client_unavailable" if "client_unavailable" in sts else "query_failed")
            lc["sso_queries"] = sso
        else:
            lc["sso_queries"] = {"status": "no_event", "events": []}
    return manifests


def _failed(exc: BaseException) -> str:
    """Query-status string for a failed archive query."""
    msg = " ".join(str(exc).split())
    return f"failed: {type(exc).__name__}: {msg[:300]}"


# SIMBAD object types (basic.otype short codes and otype_txt long forms) that are youth indicators by themselves
YOUNG_STAR_OTYPES = {"Y*O", "YSO", "Y*?", "YSO_Candidate", "TT*", "TTauri*", "TT?", "TTauri*_Candidate", "Or*", "Orion_V*", "Ae*", "Ae*_Candidate"}
# SIMBAD parent (h_link) object types of young stellar groups vs clusters of unknown age
YOUNG_GROUP_OTYPES = {"As*", "Association", "MGr", "MouvGroup", "SFR", "StarFormingRegion"}
CLUSTER_OTYPES = {"OpC", "OpenCluster", "Cl*", "Cluster*", "C?*", "ClG", "GlC", "GlobCluster"}


def _vizier_value(row: dict[str, Any], *keys: str) -> float | None:
    for k in keys:
        if k in row:
            v = _safe_float(row.get(k))
            if v is not None:
                return v
    return None


def _vizier_radec(row: dict[str, Any]) -> tuple[float | None, float | None]:
    ra = _vizier_value(row, "RAJ2000", "RA_ICRS", "_RAJ2000", "RAdeg", "RA")
    de = _vizier_value(row, "DEJ2000", "DE_ICRS", "_DEJ2000", "DEdeg", "DE", "Dec")
    return ra, de


def _neighbour_ir_flux_estimate(
    g_mag: Any, rp_mag: Any, target_w3_mjy: float | None, target_w4_mjy: float | None, vcfg: dict[str, float]
) -> dict[str, Any]:
    """Conservative W3/W4 photospheric flux of a Gaia neighbour relative to the target's observed W3/W4 flux.

    Colour assumption (configs `neighbour_assumed_*`): the neighbour is given the colours of a mid/late-M dwarf,
    RP - W3 = 3.7 and RP - W4 = 4.0 (Vega), with G - RP = 1.3 when RP is missing. These values are approximate
    (not re-derived from a published table in this change) and were chosen to be redder than any normal FGK or
    early-M star, so for a *stellar* neighbour the estimate over-predicts its mid-IR flux. It does not bound a
    galaxy or a dusty neighbour; those are screened by `deep_imaging`/`vision_rubric`. A plain Rayleigh-Jeans
    extrapolation from RP is NOT conservative for cool stars (it under-predicts a 3000 K star's 22 um flux by
    ~70x), which is why a fixed red colour is used instead.
    """
    g_f, rp_f = _safe_float(g_mag), _safe_float(rp_mag)
    if rp_f is None and g_f is None:
        return {"flux_frac": None, "flux_frac_basis": "no Gaia G/RP photometry"}
    basis = "RP" if rp_f is not None else "G"
    rp_eff = rp_f if rp_f is not None else float(g_f) - float(vcfg["neighbour_assumed_g_minus_rp"])
    f3 = mag_to_flux_mjy("W3", rp_eff - float(vcfg["neighbour_assumed_rp_minus_w3"]))
    f4 = mag_to_flux_mjy("W4", rp_eff - float(vcfg["neighbour_assumed_rp_minus_w4"]))
    fr3 = f3 / target_w3_mjy if target_w3_mjy and target_w3_mjy > 0 else None
    fr4 = f4 / target_w4_mjy if target_w4_mjy and target_w4_mjy > 0 else None
    fracs = [f for f in (fr3, fr4) if f is not None]
    return {
        "w3_est_mjy": round(f3, 6),
        "w4_est_mjy": round(f4, 6),
        "flux_frac_w3": None if fr3 is None else round(fr3, 6),
        "flux_frac_w4": None if fr4 is None else round(fr4, 6),
        "flux_frac": max(fracs) if fracs else None,
        "flux_frac_basis": f"{basis} with assumed M-dwarf colours",
    }


def _group_visits(mjds: list[float], gap_days: float) -> list[list[float]]:
    visits: list[list[float]] = []
    for m in sorted(mjds):
        if not visits or m - visits[-1][-1] > gap_days:
            visits.append([m])
        else:
            visits[-1].append(m)
    return visits


def _search_sso(
    *,
    ra: float,
    dec: float,
    pmra: float,
    pmdec: float,
    frame_mjds: list[float],
    vcfg: dict[str, float],
    cache: RawCache,
    sleep: Any,
) -> tuple[dict[str, Any], list[ManifestRecord]]:
    """SkyBoT (WISE observer C51) at the median epoch of each 2010 visit, propagated to every frame epoch."""
    match_r = float(vcfg["sso_match_radius_arcsec"])
    max_rate = float(vcfg["sso_max_rate_arcsec_per_hr"])
    max_err = float(vcfg["sso_max_pos_err_arcsec"])
    visits_out: list[dict[str, Any]] = []
    matches: list[dict[str, Any]] = []
    unconstrained: dict[str, dict[str, Any]] = {}
    manifests: list[ManifestRecord] = []
    for frames in _group_visits(frame_mjds, float(vcfg["sso_visit_gap_days"])):
        ep_mjd = float(np.median(frames))
        half_span_h = max(abs(f - ep_mjd) for f in frames) * 24.0
        radius = match_r + max_rate * max(0.5, half_span_h)
        c_ra, c_dec = propagate_position(ra, dec, pmra, pmdec, 2016.0, 2000.0 + (ep_mjd - 51544.5) / 365.25)
        visit: dict[str, Any] = {
            "epoch_mjd": ep_mjd,
            "n_frames": len(frames),
            "frame_mjd_range": [min(frames), max(frames)],
            "query_radius_arcsec": round(radius, 1),
        }
        try:
            bodies, man = skybot_cone_search(
                ra_deg=c_ra, dec_deg=c_dec, radius_arcsec=radius, epoch_jd=ep_mjd + 2400000.5,
                observer="C51", cache=cache, sleep=sleep,
            )
            manifests.append(man)
        except Exception as exc:
            visit["status"] = _failed(exc)
            visits_out.append(visit)
            continue
        visit["status"] = "ok"
        visit["n_bodies"] = len(bodies)
        ambiguous: list[str] = []
        closest: float | None = None
        for b in bodies:
            dra, ddec = b.get("dra_arcsec_hr"), b.get("ddec_arcsec_hr")
            raw_err = float(b.get("pos_err_arcsec") or 0.0)
            # A body whose ephemeris uncertainty exceeds the cap (lost or poorly observed objects reach degrees) is not
            # located by its catalogue position at all. Its uncertainty must not widen the match radius, or it would
            # "match" any target in the field. It is tested at its nominal position only and listed as unconstrained.
            err = raw_err if raw_err <= max_err else 0.0
            if raw_err > max_err:
                unconstrained[str(b["name"])] = {"name": b["name"], "class": b.get("class"), "v_mag": b.get("v_mag"),
                                                 "pos_err_arcsec": raw_err, "nominal_sep_arcsec": round(float(b.get("sep_arcsec") or 0.0), 1)}
            for f in frames:
                dt_h = (f - ep_mjd) * 24.0
                s_ra, s_dec = propagate_position(ra, dec, pmra, pmdec, 2016.0, 2000.0 + (f - 51544.5) / 365.25)
                if dra is None or ddec is None:
                    # Motion unknown: only decidable at the visit epoch itself
                    sep = angular_separation_arcsec(s_ra, s_dec, b["ra_deg"], b["dec_deg"])
                    if sep - max_rate * abs(dt_h) <= match_r + err and abs(dt_h) > 1e-3:
                        ambiguous.append(b["name"])
                        continue
                    b_ra, b_dec = b["ra_deg"], b["dec_deg"]
                else:
                    cosd = max(1e-6, math.cos(math.radians(b["dec_deg"])))
                    b_ra = b["ra_deg"] + float(dra) * dt_h / 3600.0 / cosd
                    b_dec = b["dec_deg"] + float(ddec) * dt_h / 3600.0
                sep = angular_separation_arcsec(s_ra, s_dec, b_ra, b_dec)
                closest = sep if closest is None else min(closest, sep)
                if sep <= match_r + err:
                    matches.append({"name": b["name"], "class": b.get("class"), "v_mag": b.get("v_mag"),
                                    "frame_mjd": f, "sep_arcsec": round(sep, 2), "pos_err_arcsec": raw_err})
        if ambiguous:
            visit["status"] = f"ambiguous: no rates for {sorted(set(ambiguous))[:5]}"
        visit["closest_approach_arcsec"] = None if closest is None else round(closest, 1)
        visits_out.append(visit)
    return {"frame_mjds": sorted(frame_mjds), "visits": visits_out, "matches": matches,
            "observer": "C51", "match_radius_arcsec": match_r, "max_pos_err_arcsec": max_err,
            "unconstrained_bodies": sorted(unconstrained.values(), key=lambda u: u["nominal_sep_arcsec"])}, manifests


def assign_simbad_entry(cone_rows: list[dict[str, Any]], id_rows: list[dict[str, Any]], match_radius_arcsec: float) -> dict[str, Any]:
    """Decide which SIMBAD entry, if any, is the star's own.

    `cone_rows` are the entries around the star's J2000 position, each with `sep_arcsec`; `id_rows` are the entries
    that carry the star's Gaia DR3 identifier. The star's own entry is the identifier match when there is one, else
    the nearest cone entry within `match_radius_arcsec`. Every other cone entry is a neighbour: a star a few arcsec
    away with its own SIMBAD type must not lend that type to the target.

    Returns {"own": row or None, "matched_by": "identifier" | "position" | None, "neighbours": [{main_id, otype, sep_arcsec}]}.
    """
    def _sep(row: dict[str, Any]) -> float:
        val = _safe_float(row.get("sep_arcsec"))
        return float("inf") if val is None else val

    cone = sorted(cone_rows, key=_sep)
    own: dict[str, Any] | None = None
    matched_by: str | None = None
    if id_rows:
        own, matched_by = id_rows[0], "identifier"
    elif cone and _sep(cone[0]) <= match_radius_arcsec:
        own, matched_by = cone[0], "position"
    own_name = None if own is None else str(own.get("main_id") or "").strip()
    neighbours = [
        {"main_id": str(r.get("main_id") or "").strip(), "otype": (str(r["otype_txt"]) if r.get("otype_txt") else None),
         "sep_arcsec": round(_sep(r), 3)}
        for r in cone
        if own_name is None or str(r.get("main_id") or "").strip() != own_name
    ]
    return {"own": own, "matched_by": matched_by, "neighbours": neighbours}


TMASS_CONE_RADIUS_ARCSEC = 10.0
TMASS_SELCOLS = "designation,ra,dec,j_m,h_m,k_m,j_msigcom,h_msigcom,k_msigcom,ph_qual,rd_flg,bl_flg,cc_flg"


def _fetch_tmass_cone(ra: float, dec: float, cache: RawCache) -> tuple[list[dict[str, Any]], list[ManifestRecord]]:
    """2MASS point-source rows within TMASS_CONE_RADIUS_ARCSEC of a position (IRSA Gator, then IRSA TAP)."""
    try:
        rows, man, _ = _gator_cone_cached(catalog="fp_psc", ra=ra, dec=dec, radius_arcsec=TMASS_CONE_RADIUS_ARCSEC, archive="2mass",
                                          release="fp_psc", cache=cache, timeout_s=20, selcols=TMASS_SELCOLS)
    except Exception:
        q_tm = (
            f"SELECT {TMASS_SELCOLS} FROM fp_psc "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {TMASS_CONE_RADIUS_ARCSEC / 3600.0:.6f}))"
        )
        rows, man, _ = _tap_query_cached(url=IRSA_TAP_URL, query=q_tm, archive="2mass", release="fp_psc", cache=cache, timeout_s=25)
    return rows, [man]


def tmass_psc_record(rows: list[dict[str, Any]], ra: float, dec: float, match_radius_arcsec: float) -> dict[str, Any] | None:
    """The star's 2MASS point-source row with its flags, and the other 2MASS sources of the cone.

    `ra`, `dec` are the star's place at J2000. The star's row is the nearest one within `match_radius_arcsec`; None
    when there is none. Flags are the catalogue's three-character strings in J, H, Ks order: `ph_qual` photometric
    quality, `rd_flg` read flag, `bl_flg` blend flag, `cc_flg` contamination and confusion flag ("0" = clean).
    Each neighbour carries its Ks flux relative to the star's (None when either Ks is missing).
    """
    placed = []
    for r in rows:
        r_ra, r_dec = _safe_float(r.get("ra")), _safe_float(r.get("dec"))
        if r_ra is None or r_dec is None:
            continue
        placed.append((angular_separation_arcsec(ra, dec, r_ra, r_dec), r))
    placed.sort(key=lambda p: p[0])
    if not placed or placed[0][0] > match_radius_arcsec:
        return None
    sep, own = placed[0]
    own_k = _safe_float(own.get("k_m"))

    def _flag(row: dict[str, Any], key: str) -> str | None:
        val = row.get(key)
        if val is None or str(val).strip() == "":
            return None
        # a reader that parsed "000" as the number 0 gives back one character; the catalogue strings have three
        return str(val).strip().zfill(3)

    neighbours = []
    for n_sep, r in placed[1:]:
        n_k = _safe_float(r.get("k_m"))
        ratio = None if own_k is None or n_k is None else round(10.0 ** (-0.4 * (n_k - own_k)), 3)
        neighbours.append({"designation": str(r.get("designation") or "").strip(), "sep_arcsec": round(n_sep, 2), "k_m": n_k,
                           "k_flux_ratio": ratio, "cc_flg": _flag(r, "cc_flg")})
    return {
        "designation": str(own.get("designation") or "").strip(),
        "sep_arcsec": round(sep, 3),
        "j_m": _safe_float(own.get("j_m")), "h_m": _safe_float(own.get("h_m")), "k_m": own_k,
        "j_msigcom": _safe_float(own.get("j_msigcom")), "h_msigcom": _safe_float(own.get("h_msigcom")),
        "k_msigcom": _safe_float(own.get("k_msigcom")),
        "ph_qual": _flag(own, "ph_qual"), "rd_flg": _flag(own, "rd_flg"), "bl_flg": _flag(own, "bl_flg"), "cc_flg": _flag(own, "cc_flg"),
        "cone_radius_arcsec": TMASS_CONE_RADIUS_ARCSEC,
        "neighbours": neighbours,
    }


def enrich_star_live_for_vetting(
    star: dict[str, Any],
    cfg: PipelineConfig,
    cache: RawCache,
    *,
    enrich_optical: bool = True,
    sleep: Any = time.sleep,
) -> tuple[dict[str, Any], list[ManifestRecord]]:
    """Enrich one real star using primary + backup mirrors across Gaia, SIMBAD, IRSA, MAST, VizieR, IMCCE and Data Lab.

    Every query records its outcome in `vetting_archive.query_status[name]` as "ok", "no_coverage" or
    "failed: <ExceptionType>: <msg>". Vetting inputs are written only from successful queries, so a failed
    query leaves the input absent and the check reports `not_evaluated` naming the query.
    """
    if star.get("live_enriched"):
        return star, []

    ra = float(star["ra_deg"])
    dec = float(star["dec_deg"])
    pmra = float(star.get("pmra_mas_yr", 0.0) or 0.0)
    pmdec = float(star.get("pmdec_mas_yr", 0.0) or 0.0)
    sid = str(star["source_id"])
    # SIMBAD lists a star under its Gaia DR3 number; under DR4 that is the star's probable DR3 match
    dr3_sid = str(star.get("gaia_dr3_source_id") or sid)
    manifests: list[ManifestRecord] = []
    out = json.loads(json.dumps(star))
    va: dict[str, Any] = out.setdefault("vetting_archive", {})
    # Legacy seeing-limited "deep imaging" verdicts are superseded by `neighbour_screen` + `subarcsec_imaging`.
    va.pop("deep_imaging_available", None)
    va.pop("deep_imaging_offset_galaxy", None)
    out.setdefault("allwise", {})
    qs: dict[str, str] = va.setdefault("query_status", {})
    vcfg = cfg.vetting
    flux = out.get("flux_mjy") or {}

    # 1. Gaia DR3 neighbours inside the 12" W4 beam with estimated W3/W4 flux fractions
    try:
        q_nbr = (
            f"SELECT source_id, ra, dec, phot_g_mean_mag, phot_rp_mean_mag "
            f"FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.003333))"
        )
        if gaia_dr4.is_dr4(cfg):
            nbr_rows, m_nbrs = gaia_dr4.cone_rows(ra, dec, 0.003333 * 3600.0, ("phot_g_mean_mag", "phot_rp_mean_mag"), cfg, cache,
                                                  pmra=pmra, pmdec=pmdec, timeout_s=25)
            manifests.extend(m_nbrs)
        else:
            nbr_rows, m_nbr, _ = _tap_query_cached(urls=GAIA_TAP_URLS, query=q_nbr, archive="gaia", release=cfg.gaia.release, cache=cache, timeout_s=25)
            manifests.append(m_nbr)
        nbs = []
        for nr in nbr_rows:
            if str(nr["source_id"]) == sid:
                continue
            sep = angular_separation_arcsec(ra, dec, float(nr["ra"]), float(nr["dec"]))
            est = _neighbour_ir_flux_estimate(nr.get("phot_g_mean_mag"), nr.get("phot_rp_mean_mag"), flux.get("W3"), flux.get("W4"), vcfg)
            nbs.append({"id": f"Gaia {str(cfg.gaia.release).upper()} {nr['source_id']}", "sep_arcsec": round(sep, 2), "g_mag": nr.get("phot_g_mean_mag"),
                        "rp_mag": nr.get("phot_rp_mean_mag"), **est})
        va["neighbours_in_w4_beam"] = nbs
        qs["gaia_neighbours"] = "ok"
    except Exception as exc:
        qs["gaia_neighbours"] = _failed(exc)

    # 1b. Gaia RV / NSS / variability metadata
    try:
        q_meta = (
            f"SELECT non_single_star, radial_velocity_error, rv_nb_transits, rv_method_used, "
            f"rv_chisq_pvalue, rv_amplitude_robust, phot_variable_flag "
            f"FROM gaiadr3.gaia_source WHERE source_id = {sid}"
        )
        if gaia_dr4.is_dr4(cfg):
            # DR4 keeps these in three tables; gaia_dr4.meta_row gives them under the DR3 names read below, and
            # the velocity amplitude only where DR3 gave one (method 1), so a faint star is "unconstrained" as before
            d4_meta, m_metas = gaia_dr4.meta_row(sid, cfg, cache)
            manifests.extend(m_metas)
            m_rows = [d4_meta] if d4_meta is not None else []
        else:
            m_rows, m_meta, _ = _tap_query_cached(urls=GAIA_TAP_URLS, query=q_meta, archive="gaia", release=cfg.gaia.release, cache=cache, timeout_s=20)
            manifests.append(m_meta)
        if not m_rows:
            qs["gaia_meta"] = "no_coverage"
        else:
            mr = m_rows[0]
            if mr.get("non_single_star") is not None:
                va["nss_flag"] = int(mr["non_single_star"])
            rv_amp = _safe_float(mr.get("rv_amplitude_robust"))
            rv_err = _safe_float(mr.get("radial_velocity_error"))
            rv_n = int(mr.get("rv_nb_transits") or 0)
            rv_method = int(mr.get("rv_method_used") or 0)
            rv_p = _safe_float(mr.get("rv_chisq_pvalue"))
            if rv_amp is not None:
                va["rv_scatter_kms"] = rv_amp
                va["rv_faint_unconstrained"] = False
            elif rv_err is not None and rv_n >= 2:
                # radial_velocity_error is uncertainty on the median RV; scale to epoch scatter ~ sqrt(2N/pi)*err
                va["rv_scatter_kms"] = rv_err * math.sqrt((2.0 * rv_n) / math.pi)
                # DR3 gives no p-value for a method-2 (faint) star. DR4 gives one, from the same noisy velocities.
                va["rv_faint_unconstrained"] = bool(rv_method == 2 and (rv_p is None or gaia_dr4.is_dr4(cfg)))
            elif rv_err is not None:
                va["rv_scatter_kms"] = rv_err
            if rv_p is not None:
                va["rv_chisq_pvalue"] = rv_p
            if mr.get("phot_variable_flag"):
                va["gaia_phot_variable_flag"] = str(mr["phot_variable_flag"])
            if mr.get("phot_variable_best_class"):
                va["gaia_phot_variable_best_class"] = str(mr["phot_variable_best_class"])
            if mr.get("rv_amplitude_robust_dr4") is not None:
                va["rv_amplitude_robust_dr4_kms"] = _safe_float(mr["rv_amplitude_robust_dr4"])
            qs["gaia_meta"] = "ok"
    except Exception as exc:
        qs["gaia_meta"] = _failed(exc)

    # SIMBAD and 2MASS give positions near epoch 2000, so both are searched around the star's place at J2000.
    ra2000, dec2000 = propagate_position(ra, dec, pmra, pmdec, 2016.0, 2000.0)

    # 2. SIMBAD classification (CfA Harvard primary, Strasbourg CDS backup, IDIA mirror after both). Since 1.17.0 an
    # entry is the star's own only when it carries the star's Gaia DR3 identifier or lies within
    # simbad_match_radius_arcsec of the star's J2000 position (`assign_simbad_entry`); any other entry in the cone
    # is recorded under vetting_archive.simbad_neighbours and gives the star no type.
    try:
        q_sim = (
            f"SELECT b.main_id, b.otype_txt, DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra2000:.6f}, {dec2000:.6f}))*3600.0 AS sep_arcsec "
            f"FROM basic AS b WHERE 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra2000:.6f}, {dec2000:.6f}, 0.0014)) "
            f"ORDER BY sep_arcsec ASC"
        )
        s_rows, m_sim, _ = _tap_query_cached(urls=SIMBAD_TAP_URLS, fallback_urls=SIMBAD_TAP_FALLBACK_URLS, query=q_sim, archive="simbad", release="live", cache=cache, timeout_s=15)
        manifests.append(m_sim)
        q_sim_id = (
            f"SELECT b.main_id, b.otype_txt FROM basic AS b "
            f"JOIN ident AS i ON b.oid = i.oidref WHERE i.id = 'Gaia DR3 {dr3_sid}'"
        )
        id_rows, m_sim_id, _ = _tap_query_cached(urls=SIMBAD_TAP_URLS, fallback_urls=SIMBAD_TAP_FALLBACK_URLS, query=q_sim_id, archive="simbad", release="live", cache=cache, timeout_s=15)
        manifests.append(m_sim_id)
        assigned = assign_simbad_entry(s_rows, id_rows, float(vcfg["simbad_match_radius_arcsec"]))
        own = assigned["own"]
        # Three distinct outcomes: ok + entry (simbad_type = its otype, None if SIMBAD gives none), ok + no entry
        # (simbad_type None, simbad_entry False: a real negative answer), failed (simbad_type None, status "failed: ...").
        va["simbad_entry"] = own is not None
        va["simbad_matched_by"] = assigned["matched_by"]
        va["simbad_neighbours"] = assigned["neighbours"]
        if own is not None:
            otype = own.get("otype_txt")
            out["simbad_type"] = str(otype) if otype else None
            out["name"] = str(own.get("main_id") or out["name"])
            out["known_in_literature"] = True
        else:
            out["simbad_type"] = None
        qs["simbad"] = "ok"
    except Exception as exc:
        out["simbad_type"] = None
        va.pop("simbad_entry", None)
        va.pop("simbad_matched_by", None)
        va.pop("simbad_neighbours", None)
        qs["simbad"] = _failed(exc)

    # 2b. 2MASS point-source row, its quality flags and its 2MASS neighbours (IRSA Gator fast path -> IRSA TAP),
    # since 1.17.0: input of the `tmass_quality` check
    try:
        tm_rows, tm_mans = _fetch_tmass_cone(ra2000, dec2000, cache)
        manifests.extend(tm_mans)
        rec = tmass_psc_record(tm_rows, ra2000, dec2000, float(vcfg["tmass_match_radius_arcsec"]))
        if rec is None:
            va.pop("tmass_psc", None)
            qs["tmass_psc"] = "no_coverage"
        else:
            va["tmass_psc"] = rec
            qs["tmass_psc"] = "ok"
    except Exception as exc:
        va.pop("tmass_psc", None)
        qs["tmass_psc"] = _failed(exc)

    # 3a. AllWISE coadd quality (IRSA Gator fast path -> IRSA TAP -> NOIRLab Data Lab backup)
    aw_rows: list[dict[str, Any]] = []
    aw_errors: list[str] = []
    aw_ok = False
    try:
        aw_rows, m_aw, _ = _gator_cone_cached(
            catalog="allwise_p3as_psd", ra=ra, dec=dec, radius_arcsec=5.0, archive="allwise", release="allwise", cache=cache, timeout_s=20
        )
        manifests.append(m_aw)
        aw_ok = True
    except Exception as exc:
        aw_errors.append(f"gator {_failed(exc)}")
        try:
            q_aw = (
                f"SELECT ra, dec, w4rchi2, w4m, w3rchi2, cc_flags, ext_flg, ph_qual "
                f"FROM allwise_p3as_psd WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.001))"
            )
            aw_rows, m_aw, _ = _tap_query_cached(url=IRSA_TAP_URL, query=q_aw, archive="allwise", release="allwise", cache=cache, timeout_s=25)
            manifests.append(m_aw)
            aw_ok = True
        except Exception as exc2:
            aw_errors.append(f"irsa_tap {_failed(exc2)}")
            try:
                q_aw_dl = (
                    f"SELECT ra, dec, w4rchi2, w4m, w4nm, w4snr, cc_flags, ext_flg, ph_qual "
                    f"FROM allwise.source WHERE 't' = q3c_radial_query(ra, dec, {ra:.6f}, {dec:.6f}, 0.0015)"
                )
                # Data Lab is read as CSV (the layout its Legacy Survey query is known to return); values are strings, as from Gator
                aw_rows, m_aw, _ = _tap_csv_query_cached(url=NOIRLAB_TAP_URL, query=q_aw_dl, archive="allwise", release="datalab", cache=cache, timeout_s=20)
                manifests.append(m_aw)
                aw_ok = True
            except Exception as exc3:
                aw_errors.append(f"datalab {_failed(exc3)}")
                aw_rows = []
    aw_rows = [r for r in aw_rows if _safe_float(r.get("ra")) is not None and _safe_float(r.get("dec")) is not None]
    if not aw_ok:
        qs["allwise_coadd"] = "failed: " + " | ".join(aw_errors)
    elif not aw_rows:
        qs["allwise_coadd"] = "no_coverage"
    else:
        qs["allwise_coadd"] = "ok"
        best = min(aw_rows, key=lambda r: angular_separation_arcsec(ra, dec, float(r["ra"]), float(r["dec"])))
        for key, cast in (("w4rchi2", float), ("w4m", int), ("w4nm", int), ("w3nm", int), ("w4snr", float), ("w3snr", float)):
            val = _safe_float(best.get(key))
            if val is not None:
                out["allwise"][key] = cast(val)
        if best.get("cc_flags"):
            out["allwise"]["cc_flags"] = str(best["cc_flags"])
        if best.get("ph_qual"):
            out["allwise"]["ph_qual"] = str(best["ph_qual"])
        if best.get("ext_flg") is not None:
            out["allwise"]["ext_flg"] = int(float(best["ext_flg"]))

    # 3b. WISE 2010 4-band Single-Exposure (L1b) frames (IRSA Gator fast path -> IRSA TAP)
    l1b_rows: list[dict[str, Any]] = []
    l1b_errors: list[str] = []
    l1b_ok = False
    try:
        l1b_rows, m_l1b, _ = _gator_cone_cached(
            catalog="allsky_4band_p1bs_psd", ra=ra, dec=dec, radius_arcsec=5.0, archive="allwise", release="allsky_4band_l1b", cache=cache, timeout_s=25
        )
        manifests.append(m_l1b)
        l1b_ok = True
    except Exception as exc:
        l1b_errors.append(f"gator {_failed(exc)}")
        try:
            q_l1b = (
                f"SELECT mjd, w4mpro, w4sigmpro, w4rchi2, cc_flags, qual_frame "
                f"FROM allsky_4band_p1bs_psd WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.0014))"
            )
            l1b_rows, m_l1b, _ = _tap_query_cached(url=IRSA_TAP_URL, query=q_l1b, archive="allwise", release="allsky_4band_l1b", cache=cache, timeout_s=25)
            manifests.append(m_l1b)
            l1b_ok = True
        except Exception as exc2:
            l1b_errors.append(f"irsa_tap {_failed(exc2)}")
            l1b_rows = []
    frame_mjds: list[float] = []
    if not l1b_ok:
        qs["wise_l1b"] = "failed: " + " | ".join(l1b_errors)
    else:
        w4_frames_mjy: list[float] = []
        for lr in l1b_rows:
            mjd_v = _safe_float(lr.get("mjd"))
            if mjd_v is not None:
                frame_mjds.append(mjd_v)
            w4_mag = _safe_float(lr.get("w4mpro"))
            w4_sig = _safe_float(lr.get("w4sigmpro"))
            w4_snr = _safe_float(lr.get("w4snr"))
            if w4_mag is not None and w4_sig is not None and (w4_snr is None or w4_snr >= 2.0):
                w4_frames_mjy.append(float(mag_to_flux_mjy("W4", w4_mag)))
            elif w4_mag is not None:
                # Upper-limit / non-detection frame contributes 0.0 detected flux to single-frame consistency
                w4_frames_mjy.append(0.0)
        qs["wise_l1b"] = "ok" if l1b_rows else "no_coverage"
        if w4_frames_mjy:
            out["wise_single_frames_w4_mjy"] = w4_frames_mjy
        va["wise_l1b_frame_mjds"] = sorted(frame_mjds)

    # 3c. NEOWISE-R multi-epoch W1/W2 light curve (IRSA Gator fast path -> IRSA TAP). The query and the visit binning
    #     are shared with the survey-scale NEOWISE-only path in oddstar.io.neowise_bulk.
    from oddstar.io.neowise_bulk import bin_neowise_visits, exposure_cut_settings, fetch_neowise_single_exposures, missing_moon_column

    # The same request as the survey fetch (same columns, so the same cached rows), the same exposure cut and the same
    # visit size (config 1.15.0): vetting reads the visits the search scored
    neo_rows, neo_manifests, qs["neowise"], _ = fetch_neowise_single_exposures(ra, dec, cache)
    manifests.extend(neo_manifests)

    frame_cuts = exposure_cut_settings(cfg)
    binned = bin_neowise_visits(neo_rows, ra=ra, dec=dec, pmra=pmra, pmdec=pmdec, **frame_cuts) if neo_rows else None
    no_column = missing_moon_column(binned[0]) if binned is not None else None
    if no_column:
        # The Moon cut was asked for and could not be made: no light curve, and the checks say why
        qs["neowise"], binned = no_column, None
    if binned is not None:
        neo_dict, v_win, target_w1_mag = binned
        # Field-star ensemble on the same visit grid for systematics_window (vetting-only; channel inputs unchanged)
        from oddstar.io.optical_timeseries import build_neowise_comparison

        itd = cfg.channels["ir_timedomain"]
        comp_r = float(itd["neowise_comparison_radius_arcsec"])
        # Only detections near the target's brightness are asked for: an unfiltered cone of this size is hundreds of
        # thousands of single exposures. The margin keeps a star at the edge of the magnitude window from losing its
        # fainter (or brighter) exposures, which would bias its median.
        comp_win = float(itd["neowise_comparison_mag_window"]) + NEOWISE_COMPARISON_FETCH_MARGIN_MAG
        comp_filter = f"w1mpro between {target_w1_mag - comp_win:.2f} and {target_w1_mag + comp_win:.2f}"
        try:
            c_rows, m_cmp, _ = _gator_cone_cached(
                catalog="neowiser_p1bs_psd", ra=ra, dec=dec, radius_arcsec=comp_r,
                archive="neowise", release="neowise_r_field", cache=cache, timeout_s=180,
                selcols="ra,dec,mjd,w1mpro,w2mpro,qual_frame,moon_masked", constraints=comp_filter,
            )
            manifests.append(m_cmp)
            comp = build_neowise_comparison(
                c_rows, ra=ra, dec=dec, visit_windows=v_win,
                target_w1_mag=target_w1_mag,
                exclude_moon_masked=frame_cuts["exclude_moon_masked"],
                exclude_arcsec=float(itd["neowise_comparison_exclude_arcsec"]),
                mag_window=float(itd["neowise_comparison_mag_window"]),
                min_stars=int(itd["neowise_comparison_min_stars"]),
                max_stars=int(itd["neowise_comparison_max_stars"]),
            )
            comp["query_log"] = [f"Gator neowiser_p1bs_psd {comp_r:.0f}\" cone, {comp_filter}: {len(c_rows)} rows"]
        except (ArchiveAccessError, requests.RequestException, ValueError, KeyError, OSError) as exc:
            comp = {"status": "query_failed", "n_stars": 0, "query_log": [f"{type(exc).__name__}: {str(exc)[:240]}"]}
        comp["radius_arcsec"] = comp_r
        neo_dict["comparison"] = comp
        out["neowise"] = neo_dict

    # 4. Second-instrument 18-25 um archival check (Spitzer, AKARI IRC/FIS). A catalogue row within 10" is
    #    recorded as an unverified match: the photometry is not compared with W4 here.
    sec_errors: list[str] = []
    for cat, instr_name in (("slphotdr4", "Spitzer_MIPS24"), ("akari_irc", "AKARI_IRC_18um"), ("akari_fis", "AKARI_FIS")):
        try:
            sec_rows, m_sec, _ = _gator_cone_cached(catalog=cat, ra=ra, dec=dec, radius_arcsec=10.0, archive=cat, release="live", cache=cache, timeout_s=15)
            manifests.append(m_sec)
            qs[f"second_instrument_{cat}"] = "ok"
            if sec_rows and va.get("second_instrument_ir") is None:
                va["second_instrument_ir"] = {
                    "instrument": instr_name,
                    "n_matches": len(sec_rows),
                    "interpretation": "catalogue_match_unverified",
                }
                break
        except Exception as exc:
            qs[f"second_instrument_{cat}"] = _failed(exc)
            sec_errors.append(f"{cat}: {_failed(exc)}")
    qs["second_instrument"] = "ok" if (va.get("second_instrument_ir") is not None or not sec_errors) else "failed: " + " | ".join(sec_errors)

    # 5. Radio continuum (NVSS via VizieR CfA/CDS TSV fast path -> VizieR TAP backup)
    rad_primary_err: str | None = None
    try:
        try:
            r_rows, m_rad, _ = _vizier_tsv_cone_cached(
                source="VIII/65/nvss", ra=ra, dec=dec, radius_arcsec=10.0, archive="radio_continuum", release="nvss", cache=cache, timeout_s=15
            )
        except Exception as exc_primary:
            rad_primary_err = _failed(exc_primary)  # kept so a backup failure reports both
            q_rad = (
                f"SELECT RAJ2000, DEJ2000, S1_4 AS flux_mjy FROM \"VIII/65/nvss\" "
                f"WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.0028))"
            )
            r_rows, m_rad, _ = _tap_query_cached(urls=VIZIER_TAP_URLS, query=q_rad, archive="radio_continuum", release="nvss", cache=cache, timeout_s=15)
        manifests.append(m_rad)
        hits = []
        for rr in r_rows:
            r_ra = _safe_float(rr.get("RAJ2000"))
            r_dec = _safe_float(rr.get("DEJ2000"))
            if r_ra is None or r_dec is None:
                continue
            sep = angular_separation_arcsec(ra, dec, r_ra, r_dec)
            hits.append({"survey": "NVSS", "sep_arcsec": round(sep, 2), "flux_mjy": rr.get("S1_4") or rr.get("flux_mjy")})
        va["radio_sources_within_10arcsec"] = hits
        qs["radio_nvss"] = "ok"
    except Exception as exc:
        qs["radio_nvss"] = _failed(exc) + (f" (vizier_tsv primary {rad_primary_err})" if rad_primary_err else "")

    # 6. Seeing-limited neighbour screen (PS1 DR2 mean catalogue for Dec > -30, Legacy Survey DR10 Tractor).
    #    It can provide positive evidence of a contaminant but never clears `deep_imaging` (lesson L001).
    core_r = float(vcfg["deep_screen_core_radius_arcsec"])
    ext_min = float(vcfg["deep_screen_ps1_psf_minus_kron_min"])
    faint_r = float(vcfg["deep_screen_faint_r_mag"])
    flux_frac_min = float(vcfg["deep_screen_min_flux_frac_of_excess"])
    beam_w4 = float(vcfg["w4_beam_arcsec"])
    exc_w3 = target_excess_mjy(out, "W3")
    exc_w4 = target_excess_mjy(out, "W4")
    screen: dict[str, Any] = {
        "surveys": [],
        "contaminant": None,
        "extended_neighbours": [],
        "faint_point_sources": [],
        "target_excess_mjy": {"W3": exc_w3, "W4": exc_w4},
    }

    def _note_contaminant(item: dict[str, Any]) -> None:
        if screen["contaminant"] is None:
            screen["contaminant"] = item

    if dec > -30.0:
        ps1_done = False
        try:
            p_rows, m_ps1, _ = _mast_ps1_cone_cached(ra=ra, dec=dec, radius_deg=0.0028, cache=cache, timeout_s=20)
            manifests.append(m_ps1)
            # Filter out single-frame diffraction/ghost artifacts (require nDetections >= 2)
            valid_rows = [
                pr for pr in p_rows
                if _safe_float(pr.get("raMean")) is not None and _safe_float(pr.get("decMean")) is not None and int(pr.get("nDetections") or 0) >= 2
            ]
            qs["deep_optical_ps1"] = "ok" if valid_rows else "no_coverage"
            if valid_rows:
                ps1_done = True
                screen["surveys"].append("PS1 DR2 mean catalogue (MAST)")
                for pr in valid_rows:
                    sep = angular_separation_arcsec(ra, dec, float(pr["raMean"]), float(pr["decMean"]))
                    r_psf = _safe_float(pr.get("rMeanPSFMag"))
                    r_kron = _safe_float(pr.get("rMeanKronMag"))
                    diff = (r_psf - r_kron) if (r_psf is not None and r_kron is not None) else None
                    item = {"survey": "PS1", "sep_arcsec": round(sep, 2), "r_psf": r_psf, "r_kron": r_kron,
                            "psf_minus_kron": None if diff is None else round(diff, 3)}
                    if diff is not None and diff > ext_min:
                        if sep < core_r:
                            _note_contaminant({**item, "reason": f"extended (r_PSF - r_Kron > {ext_min}) inside {core_r}\""})
                        elif sep <= beam_w4:
                            screen["extended_neighbours"].append(item)
                    elif 1.8 <= sep <= 8.0 and (r_psf is None or r_psf > faint_r):
                        screen["faint_point_sources"].append(item)
        except Exception as exc:
            qs["deep_optical_ps1"] = _failed(exc)
        if not ps1_done:
            try:
                p_rows, m_ps1v, _ = _vizier_tsv_cone_cached(
                    source="II/349/ps1", ra=ra, dec=dec, radius_arcsec=10.0, archive="deep_optical", release="ps1_vizier", cache=cache, timeout_s=15
                )
                manifests.append(m_ps1v)
                rows_v = [pr for pr in p_rows if None not in _vizier_radec(pr)]
                qs["deep_optical_ps1_vizier"] = "ok" if rows_v else "no_coverage"
                if rows_v:
                    screen["surveys"].append("PS1 DR1 (VizieR II/349, no morphology)")
                for pr in rows_v:
                    p_ra, p_dec = _vizier_radec(pr)
                    sep = angular_separation_arcsec(ra, dec, float(p_ra), float(p_dec))
                    r_mag = _safe_float(pr.get("rmag"))
                    if 1.8 <= sep <= 8.0 and (r_mag is None or r_mag > faint_r):
                        screen["faint_point_sources"].append({"survey": "PS1-VizieR", "sep_arcsec": round(sep, 2), "r_mag": r_mag})
            except Exception as exc:
                qs["deep_optical_ps1_vizier"] = _failed(exc)
    else:
        qs["deep_optical_ps1"] = "no_coverage"

    try:
        # q3c_radial_query uses the Data Lab positional index; an RA/Dec BETWEEN box does not and timed out live.
        # Data Lab's ADQL parser rejects a bare boolean function as a predicate, so it is compared with 't'
        # (verified live: the bare form is a syntax error, CONTAINS/POINT is not accepted there either).
        q_ls = (
            f"SELECT ls_id, ra, dec, type, flux_g, flux_r, flux_z, flux_w3, flux_w4, flux_ivar_w4 "
            f"FROM ls_dr10.tractor "
            f"WHERE 't' = q3c_radial_query(ra, dec, {ra:.6f}, {dec:.6f}, {LS_DR10_CONE_ARCSEC / 3600.0:.6f})"
        )
        ls_rows, m_ls, _ = _tap_csv_query_cached(url=NOIRLAB_TAP_URL, query=q_ls, archive="deep_optical", release="ls_dr10", cache=cache, timeout_s=60)
        manifests.append(m_ls)
        qs["deep_optical_ls_dr10"] = "ok" if ls_rows else "no_coverage"
        if ls_rows:
            screen["surveys"].append("Legacy Survey DR10 Tractor catalogue (with unWISE forced W3/W4)")
        for lr in ls_rows:
            l_ra = _safe_float(lr.get("ra"))
            l_dec = _safe_float(lr.get("dec"))
            if l_ra is None or l_dec is None:
                continue
            sep = angular_separation_arcsec(ra, dec, l_ra, l_dec)
            mtype = str(lr.get("type") or "")
            fr = _safe_float(lr.get("flux_r"))
            rmag = (22.5 - 2.5 * math.log10(fr)) if (fr is not None and fr > 0.0) else None
            # Tractor fluxes are AB nanomaggies: 1 nmgy = 3.631 uJy
            fw3 = (_safe_float(lr.get("flux_w3")) or 0.0) * 3.631e-3
            fw4 = (_safe_float(lr.get("flux_w4")) or 0.0) * 3.631e-3
            ivar_w4 = _safe_float(lr.get("flux_ivar_w4")) or 0.0
            if sep < core_r and ivar_w4 > 0.0:
                va["unwise_w4_snr"] = round((_safe_float(lr.get("flux_w4")) or 0.0) * math.sqrt(ivar_w4), 2)
            non_psf = mtype not in {"PSF", "DUP", ""}
            item = {"survey": "LS DR10", "sep_arcsec": round(sep, 2), "ls_type": mtype, "r_mag": None if rmag is None else round(rmag, 2),
                    "unwise_w3_mjy": round(fw3, 4), "unwise_w4_mjy": round(fw4, 4)}
            if non_psf and sep < core_r:
                _note_contaminant({**item, "reason": f"non-PSF Tractor source inside {core_r}\""})
            elif non_psf and sep <= beam_w4:
                comparable = (exc_w4 is not None and exc_w4 > 0 and fw4 >= flux_frac_min * exc_w4) or (
                    exc_w3 is not None and exc_w3 > 0 and fw3 >= flux_frac_min * exc_w3
                )
                if comparable:
                    _note_contaminant({**item, "reason": f"non-PSF source inside the W4 beam with unWISE flux >= {flux_frac_min:.0%} of the target excess"})
                else:
                    screen["extended_neighbours"].append({**item, "excess_known": exc_w4 is not None or exc_w3 is not None})
            elif not non_psf and 1.8 <= sep <= 8.0 and (rmag is None or rmag > faint_r):
                screen["faint_point_sources"].append(item)
    except Exception as exc:
        qs["deep_optical_ls_dr10"] = _failed(exc)
    va["neighbour_screen"] = screen

    # 6b. Sub-arcsecond imaging coverage (HST/JWST) from MAST CAOM
    try:
        r_sub = float(vcfg["subarcsec_imaging_search_radius_arcsec"])
        obs, m_caom = fetch_subarcsec_imaging(ra_deg=ra, dec_deg=dec, radius_arcsec=r_sub, cache=cache, sleep=sleep)
        manifests.append(m_caom)
        va["subarcsec_imaging"] = {"observations": obs[:25], "n_observations": len(obs), "search_radius_arcsec": r_sub,
                                   "collections": ["HST", "JWST"], "assessment": None}
        qs["subarcsec_imaging_mast"] = "ok"
    except Exception as exc:
        qs["subarcsec_imaging_mast"] = _failed(exc)

    # 7. Local surface density of W3/W4 sources for chance alignment (AllWISE annulus)
    try:
        r_in = float(vcfg["chance_alignment_annulus_inner_arcsec"])
        r_out = float(vcfg["chance_alignment_annulus_outer_arcsec"])
        min_snr = float(vcfg["chance_alignment_min_snr"])
        d_rows, m_den, _ = _gator_cone_cached(
            catalog="allwise_p3as_psd", ra=ra, dec=dec, radius_arcsec=r_out, archive="allwise", release="allwise_density", cache=cache,
            timeout_s=60, selcols="ra,dec,w3mpro,w3sigmpro,w3snr,w4mpro,w4sigmpro,w4snr",
        )
        manifests.append(m_den)
        srcs = []
        n_rows = 0
        for dr in d_rows:
            d_ra, d_dec = _safe_float(dr.get("ra")), _safe_float(dr.get("dec"))
            if d_ra is None or d_dec is None:
                continue
            n_rows += 1
            sep = angular_separation_arcsec(ra, dec, d_ra, d_dec)
            if sep < r_in or sep > r_out:
                continue
            s3, s4 = _safe_float(dr.get("w3snr")), _safe_float(dr.get("w4snr"))
            if (s3 is None or s3 < min_snr) and (s4 is None or s4 < min_snr):
                continue
            m3, m4 = _safe_float(dr.get("w3mpro")), _safe_float(dr.get("w4mpro"))
            srcs.append({"sep_arcsec": round(sep, 1), "w3snr": s3, "w4snr": s4,
                         "w3_mjy": None if m3 is None else round(mag_to_flux_mjy("W3", m3), 4),
                         "w4_mjy": None if m4 is None else round(mag_to_flux_mjy("W4", m4), 4)})
        if n_rows == 0:
            qs["allwise_density"] = "no_coverage"
        else:
            va["chance_alignment"] = {"catalogue": "AllWISE allwise_p3as_psd", "annulus_arcsec": [r_in, r_out], "min_snr": min_snr,
                                      "n_rows_in_cone": n_rows, "sources": srcs}
            qs["allwise_density"] = "ok"
    except Exception as exc:
        qs["allwise_density"] = _failed(exc)

    # 8. Youth indicators: GALEX NUV, ROSAT 2RXS, eRASS1 and SIMBAD group membership
    youth: dict[str, Any] = {}
    g_ra, g_dec = propagate_position(ra, dec, pmra, pmdec, 2016.0, 2008.0)  # mid GALEX AIS epoch
    try:
        g_r = float(vcfg["youth_galex_match_radius_arcsec"])
        g_cov = float(vcfg["youth_galex_coverage_radius_arcsec"])
        g_rows, m_gal = fetch_galex_sources(ra_deg=g_ra, dec_deg=g_dec, radius_arcsec=g_r, cache=cache, sleep=sleep)
        manifests.append(m_gal)
        cands = [g for g in g_rows if g["sep_arcsec"] <= g_r and g["nuv_mag"] is not None]
        n_cov: int | None = None
        if not cands:
            # No NUV source at the star. Whether that means anything depends on GALEX having observed the field at
            # all, so count catalogue sources of any kind in a wider cone (a deep field can exceed one page; any row
            # is enough to show coverage).
            cov_rows, m_cov = fetch_galex_sources(ra_deg=g_ra, dec_deg=g_dec, radius_arcsec=max(g_r, g_cov), cache=cache, sleep=sleep,
                                                  allow_truncated=True)
            manifests.append(m_cov)
            n_cov = len(cov_rows)
        if n_cov == 0:
            # The field was not observed, so a missing NUV detection says nothing about the star.
            qs["galex"] = "no_coverage"
            youth["galex"] = {"status": "no_coverage", "catalogue": "MAST Mast.Galex.Catalog", "coverage_radius_arcsec": g_cov,
                              "note": f"no GALEX source within {g_cov:.0f} arcsec; field not observed by GALEX"}
        else:
            youth["galex"] = {"status": "ok", "catalogue": "MAST Mast.Galex.Catalog", "match_radius_arcsec": g_r,
                              "coverage_radius_arcsec": g_cov, "n_sources_in_coverage_cone": n_cov,
                              "match": ({k: cands[0][k] for k in ("sep_arcsec", "nuv_mag", "nuv_err", "fuv_mag", "survey")} if cands else None)}
            qs["galex"] = "ok"
    except Exception as exc:
        qs["galex"] = _failed(exc)
        youth["galex"] = {"status": qs["galex"]}

    r_ra, r_dec = propagate_position(ra, dec, pmra, pmdec, 2016.0, 1990.8)  # ROSAT all-sky survey epoch
    try:
        x_r = float(vcfg["youth_rosat_match_radius_arcsec"])
        x_rows, m_x = heasarc_cone(table="rass2rxs", columns=["name", "ra", "dec", "count_rate", "count_rate_error", "hardness_ratio_1"],
                                   ra_deg=r_ra, dec_deg=r_dec, radius_arcsec=x_r, cache=cache, release="rosat_2rxs_heasarc", sleep=sleep)
        manifests.append(m_x)
        cands = [{"sep_arcsec": xr["sep_arcsec"], "rate_cts_s": xr["count_rate"], "hr1": xr.get("hardness_ratio_1"), "name": xr.get("name")}
                 for xr in x_rows if xr.get("count_rate") is not None]
        youth["rosat_2rxs"] = {"status": "ok", "catalogue": "HEASARC rass2rxs (2RXS, Boller et al. 2016)", "match_radius_arcsec": x_r,
                               "match": cands[0] if cands else None}
        qs["xray_2rxs"] = "ok"
    except Exception as exc:
        qs["xray_2rxs"] = _failed(exc)
        youth["rosat_2rxs"] = {"status": qs["xray_2rxs"]}

    gal_l, _ = equatorial_to_galactic(ra, dec)
    if not (180.0 <= gal_l < 360.0):
        qs["xray_erass1"] = "no_coverage"
        youth["erass1"] = {"status": "no_coverage", "note": f"eRASS1 DR covers Galactic l 180-360 deg; l={gal_l:.1f}"}
    else:
        e_ra, e_dec = propagate_position(ra, dec, pmra, pmdec, 2016.0, 2020.1)
        try:
            e_r = float(vcfg["youth_erass1_match_radius_arcsec"])
            e_rows, m_e = heasarc_cone(table="erass1main", columns=["name", "ra", "dec", "b1_flux", "b1_flux_error"],
                                       ra_deg=e_ra, dec_deg=e_dec, radius_arcsec=e_r, cache=cache, release="erass1_main_heasarc", sleep=sleep)
            manifests.append(m_e)
            cands = [{"sep_arcsec": er["sep_arcsec"], "flux_erg_cm2_s": er["b1_flux"], "name": er.get("name")}
                     for er in e_rows if er.get("b1_flux") is not None]
            youth["erass1"] = {"status": "ok", "catalogue": "HEASARC erass1main (eRASS1 main, 0.2-2.3 keV; Merloni et al. 2024)",
                               "match_radius_arcsec": e_r, "match": cands[0] if cands else None}
            qs["xray_erass1"] = "ok"
        except Exception as exc:
            qs["xray_erass1"] = _failed(exc)
            youth["erass1"] = {"status": qs["xray_erass1"]}

    try:
        q_mem = (
            f"SELECT p.main_id, p.otype, h.membership FROM h_link AS h "
            f"JOIN basic AS p ON h.parent = p.oid JOIN ident AS i ON i.oidref = h.child "
            f"WHERE i.id = 'Gaia DR3 {dr3_sid}'"
        )
        mem_rows, m_mem, _ = _tap_query_cached(urls=SIMBAD_TAP_URLS, fallback_urls=SIMBAD_TAP_FALLBACK_URLS, query=q_mem, archive="simbad", release="live_membership", cache=cache, timeout_s=15)
        manifests.append(m_mem)
        parents = [{"main_id": str(r.get("main_id")), "otype": str(r.get("otype") or ""), "membership": r.get("membership")} for r in mem_rows]
        youth["association"] = {
            "status": "ok",
            "source": "SIMBAD h_link parents",
            "parents": parents,
            "young_groups": [p for p in parents if p["otype"] in YOUNG_GROUP_OTYPES],
            "clusters": [p for p in parents if p["otype"] in CLUSTER_OTYPES],
            "simbad_object_type": out.get("simbad_type") if qs.get("simbad") == "ok" else None,
            "young_object_type": (out.get("simbad_type") in YOUNG_STAR_OTYPES) if qs.get("simbad") == "ok" else None,
        }
        qs["young_association"] = "ok"
    except Exception as exc:
        qs["young_association"] = _failed(exc)
        youth["association"] = {"status": qs["young_association"]}
    va["youth"] = youth

    # 9. Known Solar System bodies at the 2010 WISE single-exposure epochs (IMCCE SkyBoT, observer C51)
    if not l1b_ok:
        qs["skybot"] = "failed: no frame epochs because wise_l1b failed"
    elif not frame_mjds:
        qs["skybot"] = "no_coverage"
        va["sso_search"] = {"frame_mjds": [], "visits": [], "matches": [], "observer": "C51"}
    else:
        sso, m_sso = _search_sso(ra=ra, dec=dec, pmra=pmra, pmdec=pmdec, frame_mjds=frame_mjds, vcfg=vcfg, cache=cache, sleep=sleep)
        manifests.extend(m_sso)
        va["sso_search"] = sso
        bad = [v["status"] for v in sso["visits"] if v["status"] != "ok"]
        qs["skybot"] = "ok" if not bad else "failed: " + " | ".join(str(b).removeprefix("failed: ") for b in bad)

    # 10. Line-of-sight Galactic dust (IRSA DUST service). Stored apart from the per-star `ebv_sfd` used for
    #     stellar extinction, which is left untouched here.
    try:
        dust, m_dust = fetch_irsa_dust(ra_deg=ra, dec_deg=dec, cache=cache, sleep=sleep)
        manifests.append(m_dust)
        va["dust"] = dust
        qs["irsa_dust"] = "ok"
    except Exception as exc:
        qs["irsa_dust"] = _failed(exc)

    # 11. Real-pixel cutouts: AllWISE Atlas W1-W4 (measured) and a PS1 r stack (display only, Dec > -30)
    if frame_mjds:
        wise_epoch = 2000.0 + (float(np.mean(frame_mjds)) - 51544.5) / 365.25
        epoch_basis = "mean 2010 L1b frame epoch"
    else:
        wise_epoch = 2010.4
        epoch_basis = "nominal 4-band cryogenic mid-epoch"
    p_ra, p_dec = propagate_position(ra, dec, pmra, pmdec, 2016.0, wise_epoch)
    size = float(vcfg["vision_cutout_size_arcsec"])
    cut: dict[str, Any] = {"epoch_jyear": wise_epoch, "epoch_basis": epoch_basis, "pred_ra_deg": p_ra, "pred_dec_deg": p_dec,
                           "size_arcsec": size, "bands": {}, "log": []}
    try:
        images, m_cut, log = fetch_allwise_cutouts(ra=p_ra, dec=p_dec, size_arcsec=size, cache=cache, sleep=sleep)
        manifests.extend(m_cut)
        cut["log"] = log
        cut["bands"] = measure_wise_cutouts(images, ra_pred=p_ra, dec_pred=p_dec, vetting=vcfg)
        missing = [b for b in ("W3", "W4") if b not in images]
        qs["cutouts_wise"] = "ok" if not missing else f"failed: no Atlas cutout for {missing} ({'; '.join(log)})"
    except Exception as exc:
        qs["cutouts_wise"] = _failed(exc)
    if dec > -30.0:
        try:
            ps1_cut, m_pc = fetch_ps1_stack_cutout(ra=ra, dec=dec, size_arcsec=min(60.0, size), cache=cache, sleep=sleep)
            manifests.extend(m_pc)
            cut["ps1"] = ps1_cut
            qs["cutouts_ps1"] = "ok"
        except Exception as exc:
            qs["cutouts_ps1"] = _failed(exc)
    else:
        qs["cutouts_ps1"] = "no_coverage"
    va["cutouts"] = cut

    # 12. Optical time series for light-curve vetting only (pipeline_agreement, second_survey).
    #     Stored under lightcurves.tess_sectors / lightcurves.optical_surveys so channel inputs stay unchanged.
    if enrich_optical:
        opt_mans = _enrich_optical_timeseries(out, cache, cfg)
        manifests.extend(opt_mans)

    # --- [star-model] 3D dust (Bayestar19) at the star's distance; self-contained block, see oddstar.io.dust3d ---
    from oddstar.io.dust3d import query_bayestar19_at_distance

    d3, m_d3 = query_bayestar19_at_distance(
        ra_deg=ra,
        dec_deg=dec,
        distance_pc=out.get("distance_pc"),
        parallax_mas=out.get("parallax_mas"),
        parallax_err_mas=out.get("parallax_err_mas"),
        cache=cache,
        ebv_per_unit=float(cfg.vetting["bayestar19_ebv_per_unit"]),
    )
    manifests.extend(m_d3)
    out["vetting_archive"]["dust3d"] = d3
    # --- [star-model] end 3D dust block ---

    out["live_enriched"] = True
    return out, manifests
