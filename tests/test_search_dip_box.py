"""The dip the search flagged must be in the second extraction of the same images (config 1.16.0).

Regression for Gaia DR3 6320500639030735872 (halo batch 5): the search flagged a 4.7% box (S/N 12.4) in TESS sector
51, in the first day after a ten-day gap, where the QLP series scatters by 2.2%. The TESScut extraction of the same
images is flat there (0.5% +/- 0.1%). pipeline_agreement did not say so: its running median erases a dip next to a
gap from both series, and an edge-zone candidate in the star's other sector kept the check `not_evaluated`. The star
stayed at Tier C. Offline: every light curve here is synthetic.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest

from oddstar.config import load_config
from oddstar.schemas import ChannelScore
from oddstar.vet import lc_checks as lcc
from oddstar.vet.engine import vet_target

from test_lc_vetting_live import live_star, tess_sector


@pytest.fixture(scope="module")
def cfg() -> Any:
    return load_config()[0]


def _after_gap_sector(*, both: bool = False, qlp_noise: float = 0.022, tesscut_noise: float = 0.0025, seed: int = 4) -> dict[str, Any]:
    """Sector 51 as the star has it: 5.6 days of data, a ten-day gap, then 2.6 days whose first day is the box.

    The QLP series reads 4.7% low in the box and is noisy after the gap; the TESScut series is flat unless `both`.
    """
    rng = np.random.default_rng(seed)
    t = np.concatenate([np.arange(2698.9, 2704.5, 1 / 48), np.arange(2714.93, 2717.52, 1 / 48)])
    after = t > 2710.0
    box = (t >= 2714.65) & (t <= 2715.65)
    fq = 1.0 + rng.normal(0, 0.0057, len(t))
    fq[after] = 1.0 + rng.normal(0, qlp_noise, int(after.sum()))
    fq[box] -= 0.047
    fc = 1.0 + rng.normal(0, tesscut_noise, len(t))
    if both:
        fc[box] -= 0.047
    return {"sector": 51, "time_btjd": t.tolist(), "flux_qlp_raw": fq.tolist(), "flux_tesscut": fc.tolist(), "n_per_bin": [2] * len(t),
            "cadence_days": 600.0 / 86400.0, "bkg_frac": [2.0] * len(t), "centroid_dcol_px": [0.0] * len(t),
            "centroid_drow_px": [0.0] * len(t), "target_px": [6.0, 6.0], "neighbour_px": []}


SEARCH_DIP = {"sector": 51, "btjd": 2715.1516, "depth": 0.047, "duration_hours": 24.0, "snr": 12.39}


def test_box_is_measured_in_both_extractions_without_the_running_median(cfg: Any) -> None:
    box = lcc.search_dip_box({"tess_sectors": [_after_gap_sector()], "search_dip": SEARCH_DIP}, cfg)
    assert box is not None and box["verdict"] == "absent"
    assert box["n_box"] >= 30 and box["n_reference"] >= 80 and box["segment_btjd"][0] > 2714.0  # the segment after the gap only
    assert box["depth_qlp"] == pytest.approx(0.047, abs=0.012) and abs(box["depth_tesscut"]) < 0.003
    assert box["required_depth"] == pytest.approx(0.5 * 0.047) and box["sigma"] == 3.0
    assert "does not show it" in box["note"] and "sector 51" in box["note"]
    # The same box in both extractions is there
    both = lcc.search_dip_box({"tess_sectors": [_after_gap_sector(both=True)], "search_dip": SEARCH_DIP}, cfg)
    assert both is not None and both["verdict"] == "not_absent" and both["depth_tesscut"] == pytest.approx(0.047, abs=0.004)
    assert "does not show it" not in both["note"]
    # A second extraction too noisy to say the box is missing does not fail it
    noisy = lcc.search_dip_box({"tess_sectors": [_after_gap_sector(tesscut_noise=0.06)], "search_dip": SEARCH_DIP}, cfg)
    assert noisy is not None and noisy["verdict"] == "not_absent" and noisy["depth_tesscut"] + 3.0 * noisy["err_tesscut"] >= 0.0235


def test_box_cannot_be_measured_or_is_not_there_to_measure(cfg: Any) -> None:
    sec = _after_gap_sector()
    # No search dip, or its sector is not among the vetting light curves: nothing to measure (search_dip_gap covers the latter)
    assert lcc.search_dip_box({"tess_sectors": [sec]}, cfg) is None
    assert lcc.search_dip_box({"tess_sectors": [sec], "search_dip": dict(SEARCH_DIP, sector=52)}, cfg) is None
    # A box inside the ten-day gap holds no sample
    gap = lcc.search_dip_box({"tess_sectors": [sec], "search_dip": dict(SEARCH_DIP, btjd=2709.0)}, cfg)
    assert gap is not None and gap["verdict"] == "not_measured" and gap["n_box"] == 0
    # A box that fills its whole segment has no reference
    whole = lcc.search_dip_box({"tess_sectors": [sec], "search_dip": dict(SEARCH_DIP, btjd=2716.2, duration_hours=72.0)}, cfg)
    assert whole is not None and whole["verdict"] == "not_measured" and whole["n_reference"] < lcc.SEARCH_DIP_BOX_MIN_REFERENCE


def test_pipeline_agreement_fails_a_dip_the_second_extraction_does_not_show(tmp_path: Path, cfg: Any) -> None:
    rng = np.random.default_rng(21)
    edge_elsewhere = tess_sector(rng, sector=91, dip=0.06, dip_t=2144.75, dip_len=0.5)  # an edge-zone candidate in another sector
    star = live_star(tess_sectors=[_after_gap_sector(), edge_elsewhere], search_dip=SEARCH_DIP)
    # Without the search's box in front of it (the state before 1.16.0, reproduced by removing the dip) the check is held open
    held = lcc.check_pipeline_agreement(live_star(tess_sectors=[_after_gap_sector(), edge_elsewhere]), cfg, tmp_path / "held")
    assert held.status == "not_evaluated" and held.metrics["search_dip_box"] is None
    res = lcc.check_pipeline_agreement(star, cfg, tmp_path / "fail")
    assert res.status == "fail" and res.note.startswith("Not in the second extraction: the dip the search flagged (sector 51")
    assert res.evidence and Path(res.evidence).exists()
    assert res.metrics["search_dip_box"]["verdict"] == "absent" and res.metrics["detrend_edge_zone_candidates"]
    # The same box in both extractions does not fail on this test (the edge-zone candidate still holds the check open)
    both = live_star(tess_sectors=[_after_gap_sector(both=True), edge_elsewhere], search_dip=SEARCH_DIP)
    res_b = lcc.check_pipeline_agreement(both, cfg, tmp_path / "both")
    assert res_b.status != "fail" or "Not in the second extraction" not in res_b.note
    assert res_b.metrics["search_dip_box"]["verdict"] == "not_absent"


def test_a_clean_dip_in_both_extractions_still_passes(tmp_path: Path, cfg: Any) -> None:
    rng = np.random.default_rng(2)
    sec = tess_sector(rng, dip=0.06)  # mid-orbit, in both series
    sd = {"sector": 31, "btjd": 2150.5, "depth": 0.06, "duration_hours": 18.0, "snr": 30.0}
    res = lcc.check_pipeline_agreement(live_star(tess_sectors=[sec], search_dip=sd), cfg, tmp_path / "clean")
    assert res.status == "pass", res.note
    assert res.metrics["search_dip_box"]["verdict"] == "not_absent" and res.metrics["search_dip_box"]["depth_tesscut"] == pytest.approx(0.06, abs=0.01)


def test_vetting_rejects_the_star_instead_of_leaving_it_open(tmp_path: Path, cfg: Any) -> None:
    from oddstar.fuse.engine import assign_tier

    rng = np.random.default_rng(21)
    star = live_star(tess_sectors=[_after_gap_sector(), tess_sector(rng, sector=91, dip=0.06, dip_t=2144.75, dip_len=0.5)], search_dip=SEARCH_DIP)
    score = ChannelScore(source_id="1", channel="optical_dips", raw_statistic=12.39, false_alarm_prob=3.5e-7, flagged=True, rank_score=12.0, summary="test")
    vetting = vet_target(star, [score], cfg, tmp_path / "vet")
    by = {v.check: v.status for v in vetting}
    assert by["pipeline_agreement"] == "fail"
    tier, reason = assign_tier([score], vetting, cfg)
    assert tier == "Rejected" and reason is not None and "pipeline_agreement" in reason
