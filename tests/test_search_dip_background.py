"""A dip that is an error of the subtracted sky background fails systematics_window (config 1.18.0).

Regression for Gaia DR3 6780526790741016576 (halo batch 7, review/adversarial-2026-11-28b.md): the search flagged a
3.7% box of 6 hours in TESS sector 1. The sky background rose over the whole field for those 7 hours and both
extractions over-subtracted it, so pipeline_agreement passed. The background test of systematics_window compared the
rise with the scatter of the whole sector (3.5 sigma, limit 5) and passed too. The star stayed at Tier C. The depth of
the dip grows with the aperture (1.9%, 3.3%, 5.2%, 7.2% in 3, 8, 19 and 39 pixels): the missing flux follows the
number of pixels, not the star's light. Offline: every image here is synthetic.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest

from oddstar.config import load_config
from oddstar.io import optical_timeseries as ot
from oddstar.schemas import ChannelScore
from oddstar.vet import lc_checks as lcc
from oddstar.vet.engine import vet_target

from test_lc_vetting_live import live_star

X0, Y0 = 6.2, 5.9
STAR_FLUX = 700.0
BOX_T, BOX_HOURS, DEPTH = 1342.641, 6.0, 0.037
SEARCH_DIP = {"sector": 1, "btjd": BOX_T, "depth": DEPTH, "duration_hours": BOX_HOURS, "snr": 22.87}


@pytest.fixture(scope="module")
def cfg() -> Any:
    return load_config()[0]


def _sector(*, star_dip: float = 0.0, rise: float = 0.0, bowl: float = 0.0, growth: bool = True, seed: int = 7) -> dict[str, Any]:
    """Sector 1 as the pipeline builds it, from a synthetic 13 x 13 pixel cube with a 30-minute cadence.

    One star of 700 units at (X0, Y0) on a background of 150 units per pixel. The orbit that holds the box is quiet;
    in the other orbit the background swings by hundreds of units, as scattered light does, so the scatter of the
    background over the whole sector is large. In the box the star loses `star_dip` of its light and the background
    rises by `rise` units per pixel, times (1 + `bowl` x the squared distance from the star in pixels). With a bowl
    the annulus at 4 to 6 pixels sees more of the rise than the pixels under the star, and its median over-subtracts.
    """
    rng = np.random.default_rng(seed)
    t = np.concatenate([np.arange(1339.8, 1347.4, 1 / 48), np.arange(1349.6, 1358.6, 1 / 48)])
    yy, xx = np.mgrid[0:13, 0:13]
    rho2 = (xx - X0) ** 2 + (yy - Y0) ** 2
    psf = np.exp(-0.5 * rho2 / 0.8**2)
    psf *= STAR_FLUX / psf.sum()
    in_box = np.abs(t - BOX_T) <= 0.5 * BOX_HOURS / 24.0
    base = 150.0 + np.where(t > 1349.0, 400.0 * np.abs(np.sin((t - 1349.6) * 1.7)), 0.0)
    cube = base[:, None, None] + rng.normal(0.0, 1.5, (len(t), 13, 13))
    cube += np.where(in_box, 1.0 - star_dip, 1.0)[:, None, None] * psf[None]
    cube += np.where(in_box, rise, 0.0)[:, None, None] * (1.0 + bowl * rho2)[None]
    ph = ot.cube_photometry(t, cube, np.zeros(len(t), dtype=int), X0, Y0)
    assert ph is not None
    # The first extraction over-subtracts in the same way: it is the second one with its own noise
    f_q = ph["flux"] * (1.0 + rng.normal(0.0, 0.004, len(ph["flux"])))
    rec = ot.tess_sector_record(1, ph["time"], f_q, ph)
    assert isinstance(rec, dict)
    if not growth:
        for key in ("growth_radii_px", "growth_n_px", "growth_flux"):
            rec.pop(key)
    return rec


def _artefact(**kw: Any) -> dict[str, Any]:
    """A rise of 60 units per pixel with a bowl that leaves about 3 units per pixel over-subtracted: no star dims."""
    return _sector(rise=60.0, bowl=0.0021, **kw)


def test_extraction_measures_the_star_in_concentric_apertures() -> None:
    rec = _sector()
    assert rec["growth_radii_px"] == list(ot.TESS_GROWTH_RADII_PX) == [1.0, 1.6, 2.5, 3.5]
    n_px = rec["growth_n_px"]
    assert n_px == sorted(n_px) and len(set(n_px)) == 4 and n_px[1] == 8
    g = np.asarray(rec["growth_flux"])
    assert g.shape == (4, len(rec["time_btjd"]))
    level = np.median(g, axis=1)
    # more of the star's light in each wider aperture, nearly all of it in the widest, and the 1.6 px row is the pipeline's flux
    assert np.all(np.diff(level) > 0) and level[3] == pytest.approx(STAR_FLUX, rel=0.02)
    assert g[1] / np.median(g[1]) == pytest.approx(np.asarray(rec["flux_tesscut"]), abs=1e-4)


def test_background_error_grows_with_the_aperture_and_a_dimming_does_not(cfg: Any) -> None:
    bg = lcc.search_dip_background({"tess_sectors": [_artefact()], "search_dip": SEARCH_DIP}, cfg)
    assert bg is not None and bg["verdict"] == "background" and bg["excursion"] is True
    assert bg["bkg_excess_sigma"] >= 5.0 and bg["bkg_excess_frac"] > 0.5  # most of the star's flux, far above the local scatter
    gr = bg["growth"]
    assert gr["verdict"] == "background_like" and gr["sigma"] == 3.0 and gr["required_star_depth"] == pytest.approx(0.5 * DEPTH)
    depths = gr["depth_by_aperture"]
    assert depths == sorted(depths) and depths[3] > 2.0 * depths[0] and depths[1] == pytest.approx(0.04, abs=0.012)
    assert abs(gr["depth_star"]) < 0.008 and gr["depth_star"] + 3.0 * gr["err_star"] < 0.5 * DEPTH
    assert gr["pixel_deficit"] == pytest.approx(3.0, abs=0.8) and gr["pixel_deficit"] >= 3.0 * gr["err_pixel"]
    assert "follows the pixels" in bg["note"] and "sector 1" in bg["note"]
    # The star dims by the same 3.7% and the background is flat: the same depth in every aperture
    real = lcc.search_dip_background({"tess_sectors": [_sector(star_dip=DEPTH)], "search_dip": SEARCH_DIP}, cfg)
    assert real is not None and real["verdict"] == "clear" and real["excursion"] is False
    assert real["growth"]["verdict"] == "not_background_like" and real["growth"]["depth_star"] == pytest.approx(DEPTH, abs=0.006)
    assert max(real["growth"]["depth_by_aperture"]) - min(real["growth"]["depth_by_aperture"]) < 0.012
    # The star dims while the background rises evenly: the annulus subtracts the rise and the dip is the star's
    both = lcc.search_dip_background({"tess_sectors": [_sector(star_dip=DEPTH, rise=60.0)], "search_dip": SEARCH_DIP}, cfg)
    assert both is not None and both["excursion"] is True and both["verdict"] == "clear"
    assert both["growth"]["verdict"] == "not_background_like" and both["growth"]["depth_star"] == pytest.approx(DEPTH, abs=0.006)
    # The star dims on top of the background error: the part that follows the star's light is there, so it is not failed
    mixed = lcc.search_dip_background({"tess_sectors": [_artefact(star_dip=DEPTH)], "search_dip": SEARCH_DIP}, cfg)
    assert mixed is not None and mixed["verdict"] == "clear" and mixed["growth"]["depth_star"] == pytest.approx(DEPTH, abs=0.008)


def test_background_cannot_be_measured(cfg: Any) -> None:
    sec = _artefact()
    assert lcc.search_dip_background({"tess_sectors": [sec]}, cfg) is None
    assert lcc.search_dip_background({"tess_sectors": [sec], "search_dip": dict(SEARCH_DIP, sector=2)}, cfg) is None
    # A box in the gap between the orbits holds no sample
    gap = lcc.search_dip_background({"tess_sectors": [sec], "search_dip": dict(SEARCH_DIP, btjd=1348.5)}, cfg)
    assert gap is not None and gap["verdict"] == "not_measured" and gap["n_box"] == 0
    # No concentric apertures (light curves stored before 1.18.0): the rise is seen, its nature is not
    old = lcc.search_dip_background({"tess_sectors": [_artefact(growth=False)], "search_dip": SEARCH_DIP}, cfg)
    assert old is not None and old["excursion"] is True and old["growth"]["verdict"] == "not_measured"
    assert old["verdict"] == "excursion_untested"
    # No background series at all
    bare = {k: v for k, v in sec.items() if k != "bkg_frac"}
    none = lcc.search_dip_background({"tess_sectors": [bare], "search_dip": SEARCH_DIP}, cfg)
    assert none is not None and none["verdict"] == "not_measured" and "no background series" in none["note"]


def test_systematics_window_fails_the_background_dip_that_both_extractions_show(tmp_path: Path, cfg: Any) -> None:
    star = live_star(tess_sectors=[_artefact()], search_dip=SEARCH_DIP)
    # Both extractions show the box, so the comparison of the two has nothing to say against it
    agree = lcc.check_pipeline_agreement(star, cfg, tmp_path / "agree")
    assert agree.status == "pass", agree.note
    assert agree.metrics["search_dip_box"]["verdict"] == "not_absent" and "both subtract a background" in agree.note
    res = lcc.check_systematics_window(star, cfg, tmp_path / "sys")
    assert res.status == "fail" and res.note.startswith("Sky background, not the star: the dip the search flagged (sector 1")
    assert res.evidence and Path(res.evidence).exists()
    assert res.metrics["search_dip_background"]["verdict"] == "background"
    # The test of the whole sector, the only one before 1.18.0, does not flag the event: the other orbit's background swings too far
    event = next(e for e in res.metrics["tess"]["events"] if e["above_min_depth"])
    assert event["bkg_flag"] is False and event["bkg_excess_sigma"] < 5.0 and res.metrics["tess"]["status"] == "pass"
    # Without the search's box in front of it the check passes, as it did
    assert lcc.check_systematics_window(live_star(tess_sectors=[_artefact()]), cfg, tmp_path / "nobox").status == "pass"
    # A rise whose growth cannot be measured holds the check open; it does not pass
    held = lcc.check_systematics_window(live_star(tess_sectors=[_artefact(growth=False)], search_dip=SEARCH_DIP), cfg, tmp_path / "held")
    assert held.status == "not_evaluated" and held.note.startswith("The sky background rose at the flagged dip")
    # A dimming of the star under an even rise of the background is not failed by this test
    real = lcc.check_systematics_window(live_star(tess_sectors=[_sector(star_dip=DEPTH, rise=60.0)], search_dip=SEARCH_DIP), cfg, tmp_path / "real")
    assert real.metrics["search_dip_background"]["verdict"] == "clear" and not real.note.startswith("Sky background")


def test_vetting_rejects_the_star_instead_of_leaving_it_open(tmp_path: Path, cfg: Any) -> None:
    from oddstar.fuse.engine import assign_tier

    star = live_star(tess_sectors=[_artefact()], search_dip=SEARCH_DIP)
    score = ChannelScore(source_id="1", channel="optical_dips", raw_statistic=22.87, false_alarm_prob=1e-9, flagged=True, rank_score=22.0, summary="test")
    vetting = vet_target(star, [score], cfg, tmp_path / "vet")
    by = {v.check: v.status for v in vetting}
    assert by["pipeline_agreement"] == "pass" and by["systematics_window"] == "fail"
    tier, reason = assign_tier([score], vetting, cfg)
    assert tier == "Rejected" and reason is not None and "systematics_window" in reason
