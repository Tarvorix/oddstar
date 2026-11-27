"""`inspect --live` gives the dip and line channels the same survey data `search --live` gives them (offline, fake HTTP).

Before this, one-star mode loaded TESS only where the vetting checks read it and loaded no spectra, so the two
channels measured nothing and reported "not flagged" for a star they had never looked at.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from oddstar import cli
from oddstar.channels import build_channel
from oddstar.channels.optical_dips.channel import tess_search_status
from oddstar.config import load_config
from oddstar.io import optical_timeseries as ot
from oddstar.io.cache import RawCache
from oddstar.io.fixtures_data import generate_field_sample
from oddstar.sample import resolve_star_record

from test_lamost_bulk import _survey as lamost_survey
from test_tess_bulk import _survey as tess_survey


@pytest.fixture(scope="module")
def cfg() -> Any:
    return load_config()[0]


def _install_both(monkeypatch: pytest.MonkeyPatch) -> None:
    """Fake MAST and fake LAMOST behind the one HTTP function both loaders use."""
    _, bucket = tess_survey()
    bucket.install(monkeypatch)
    tess_get = ot._get_with_retries
    _, lamost = lamost_survey()
    lamost.install(monkeypatch)
    lamost_get = ot._get_with_retries

    def get(url: str, params: Any = None, **kw: Any) -> Any:
        return tess_get(url, params, **kw) if url in bucket.files else lamost_get(url, params, **kw)

    monkeypatch.setattr(ot, "_get_with_retries", get)
    monkeypatch.setattr("time.sleep", lambda s: None)


def _star(sid: str) -> dict[str, Any]:
    """A star as the single-star fetch returns it: no search light curve, no spectrum."""
    return {"source_id": sid, "ra_deg": 10.0 + 0.01 * int(sid), "dec_deg": -20.0, "pmra_mas_yr": 3.0, "pmdec_mas_yr": -2.0,
            "distance_pc": 150.0, "teff_k": 5500.0, "spectra": {},
            "lightcurves": {"tess_time_btjd": [], "tess_flux_qlp": [], "tess_flux_tesscut": [], "tess_sectors": [{"sector": 32}]},
            "vetting_archive": {"query_status": {"simbad": "ok"}}}


def test_one_star_gets_the_light_curve_and_spectra_the_sample_search_uses(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, cfg: Any) -> None:
    _install_both(monkeypatch)
    cache = RawCache(tmp_path / "raw")
    before = _star("2")
    dips = build_channel("optical_dips", cfg, tmp_path)
    assert tess_search_status(before, cfg) == "no_light_curve" and dips.measure(before, {}).values["n_points_searched"] == 0.0

    star, manifests = cli._attach_single_star_search_data(before, cfg, cache)

    # The dip channel now has the star's own light curve and finds the 8% dip of the second sector
    assert tess_search_status(star, cfg) == "searched" and star["tess_fetch"]["status"] == "ok"
    m = dips.measure(star, {})
    assert m.values["n_points_searched"] > 0 and m.values["best_sector"] == 32.0 and dips.score(m).flagged
    assert m.values["dip_depth"] == pytest.approx(0.08, abs=0.01)
    # The line channel now has two epochs and measures the emission line both hold
    assert star["spectra_fetch"]["status"] == "ok" and star["vetting_archive"]["query_status"]["spectra"] == "ok"
    lines = build_channel("spectral_lines", cfg, tmp_path)
    assert lines.measure(star, {}).values["max_residual_snr"] > 0.0
    # What the vetting enrichment stored is kept, the input is not changed, and the spectra fetched are on record
    assert star["lightcurves"]["tess_sectors"] == [{"sector": 32}] and star["vetting_archive"]["query_status"]["simbad"] == "ok"
    assert before["lightcurves"]["tess_time_btjd"] == [] and "tess_fetch" not in before
    assert manifests and set(star["spectra_fetch"]["manifest_ids"]) <= set(manifests)


def test_a_star_without_survey_data_is_not_searched_and_says_why(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, cfg: Any) -> None:
    _install_both(monkeypatch)
    cache = RawCache(tmp_path / "raw")
    star, manifests = cli._attach_single_star_search_data(_star("3"), cfg, cache)  # no TIC entry, one LAMOST epoch
    assert tess_search_status(star, cfg) == "no_coverage" and star["lightcurves"]["tess_time_btjd"] == []
    assert star["spectra_fetch"]["status"] == "single_epoch" and star["spectra"] == {}
    star, _ = cli._attach_single_star_search_data(_star("4"), cfg, cache)  # every TESS sector fails, no LAMOST spectrum
    assert tess_search_status(star, cfg) == "failed" and star["spectra_fetch"]["status"] == "no_coverage"


def test_inspect_live_measures_the_dip_channel_on_real_points(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, cfg: Any) -> None:
    """The whole one-star path: the dossier's dip channel holds searched points, not zeros."""
    _install_both(monkeypatch)
    base = json.loads(json.dumps(resolve_star_record("4582145718700356096", cfg)))
    base.update({k: v for k, v in _star("2").items() if k in ("source_id", "ra_deg", "dec_deg", "pmra_mas_yr", "pmdec_mas_yr")})
    # The single-star fetch returns no search light curve (its TESS data sit where only the checks read them)
    base["lightcurves"] = dict(base.get("lightcurves") or {}, tess_time_btjd=[], tess_flux_qlp=[], tess_flux_tesscut=[], tess_sector=[])
    base["spectra"] = {}
    field = generate_field_sample(n_stars=60, seed=cfg.sample.seed, gaia_release=cfg.gaia.release)
    monkeypatch.setattr(cli, "fetch_single_star_live", lambda sid, cfg, cache: (json.loads(json.dumps(base)), []))
    monkeypatch.setattr(cli, "fetch_live_halo_bulge_sample", lambda cfg, cache, **kw: (field, []))
    monkeypatch.setattr(cli, "RawCache", lambda *a, **kw: RawCache(tmp_path / "raw"))

    dossier, json_p, _ = cli._inspect_single_target("2", cfg, "testhash", tmp_path, run_id="t-inspect-live", live=True)

    by_name = {c.name: c for c in dossier.channels}
    assert by_name["optical_dips"].measurements["n_points_searched"] > 0
    assert by_name["optical_dips"].flagged and by_name["optical_dips"].measurements["best_sector"] == 32.0
    assert by_name["spectral_lines"].measurements["max_residual_snr"] > 0.0
    assert json_p.exists() and json_p.is_relative_to(tmp_path)
