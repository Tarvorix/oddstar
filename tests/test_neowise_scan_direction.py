"""An infrared variation that is an offset between the two halves of the year fails systematics_window
(config 1.20.0).

Regression for Gaia DR4 5764277364604024960 (LP 606-59; DR4 halo batch 1, run `v1190-halo-dr4-b1a-ir_timedomain`):
flagged with reduced chi-square 15.7 in W1 and 14.4 in W2 over 21 NEOWISE visits and put at Tier B with all seven
checks passed. The eleven visits of April and May average 4.38 mJy in W1 and 2.36 mJy in W2, the ten visits of
November 5.01 and 2.71 mJy: 15 per cent more in both bands. Within each half the scatter is no larger than the
quoted errors. WISE scans a star in opposite directions half a year apart, and HD 77353 (W1 = 2.15) lies one frame
step along the scan: its afterimage is on the star in the November scans only (`review/adversarial-2026-12-04.md`).
The ten comparison stars are steady, so the tests of the ensemble passed. Offline: every light curve here is
synthetic.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest

from oddstar.config import load_config
from oddstar.fuse.engine import assign_tier
from oddstar.schemas import ChannelScore
from oddstar.vet import lc_checks as lcc
from oddstar.vet.engine import vet_target

from test_lc_vetting_live import live_star, step_neowise
from test_neowise_disturbed_visits import _ensemble

N = 21


@pytest.fixture(scope="module")
def cfg() -> Any:
    return load_config()[0]


def _visits(offset_mag: float = 0.149, *, n: int = N, seed: int = 3, extra_mag: np.ndarray | None = None) -> dict[str, Any]:
    """`n` half-yearly visits of a steady star with 2 per cent errors; every second visit is `offset_mag` brighter
    in W1 and W2 alike. `extra_mag` adds a change of the star itself (magnitudes, positive is fainter)."""
    rng = np.random.default_rng(seed)
    mjd = 56781.9 + np.arange(n) * 181.7
    m = np.where(np.arange(n) % 2 == 1, -offset_mag, 0.0) + (extra_mag if extra_mag is not None else 0.0)
    w1 = 4.38 * 10 ** (-0.4 * (m + rng.normal(0.0, 0.008, n)))
    w2 = 2.36 * 10 ** (-0.4 * (m + rng.normal(0.0, 0.015, n)))
    return {"mjd": mjd.tolist(), "w1_mjy": w1.tolist(), "w2_mjy": w2.tolist(), "w1_err_mjy": (w1 * 0.02).tolist(), "w2_err_mjy": (w2 * 0.02).tolist()}


def _star(neo: dict[str, Any], comp: dict[str, Any] | None) -> dict[str, Any]:
    star = live_star()
    star["neowise"] = dict(neo, comparison=comp) if comp is not None else dict(neo)
    return star


def test_offset_between_the_halves_of_the_year_fails(tmp_path: Path, cfg: Any) -> None:
    neo = _visits()
    var = lcc._ir_variation(neo, cfg)
    assert var["active"] is True and var["chi2_w1"] > 10 and var["chi2_w2"] > 10
    res = lcc.check_systematics_window(_star(neo, _ensemble(n=N)), cfg, tmp_path / "alt")
    assert res.status == "fail" and "scan direction, not the star" in res.note and res.evidence and Path(res.evidence).exists()
    scan = res.metrics["neowise"]["scan_direction"]
    assert scan["follows_scan_direction"] is True and sorted(scan["n_visits"]) == [10, 11]
    # The split by the time of year is the split into every second visit
    assert scan["visits_first_half"] in (list(range(0, N, 2)), list(range(1, N, 2)))
    assert abs(scan["offset_w1_mag"]) == pytest.approx(0.149, abs=0.02) and abs(scan["offset_w2_mag"]) == pytest.approx(0.149, abs=0.03)
    assert min(scan["offset_w1_sigma"], scan["offset_w2_sigma"]) > cfg.channels["ir_timedomain"]["systematics_scan_direction_sigma"]
    assert scan["variation_without_offset"]["active"] is False
    # The rule does not read the comparison stars: without them the alternation fails all the same
    alone = lcc.check_systematics_window(_star(neo, None), cfg, tmp_path / "alone")
    assert alone.status == "fail" and "scan direction, not the star" in alone.note


def test_a_change_of_the_star_is_not_an_offset(tmp_path: Path, cfg: Any) -> None:
    idx = np.arange(N)
    changes = {
        "step": np.where(idx >= N // 2, -0.3, 0.0),
        "trend": 0.02 * idx,
        "one visit": np.where(idx == 12, 0.4, 0.0),
        "fading over two years": np.where((idx >= 8) & (idx < 12), 0.25, 0.0),
    }
    for name, extra in changes.items():
        neo = _visits(0.0, extra_mag=extra)
        assert lcc._ir_variation(neo, cfg)["active"] is True, name
        scan = lcc._scan_direction(neo, cfg)
        assert scan is not None and scan["follows_scan_direction"] is False and scan["variation_without_offset"]["active"] is True, name
        res = lcc.check_systematics_window(_star(neo, _ensemble(n=N)), cfg, tmp_path / name.replace(" ", "_"))
        assert res.status == "pass" and "scan direction" not in res.note, name
        assert res.metrics["neowise"]["metrics"]["scan_direction"]["follows_scan_direction"] is False
    # The step fixture of the older tests, which has no offset at all
    assert lcc._scan_direction(step_neowise(np.random.default_rng(2)), cfg)["follows_scan_direction"] is False


def test_offset_on_top_of_a_change_of_the_star_passes(tmp_path: Path, cfg: Any) -> None:
    neo = _visits(0.149, extra_mag=np.where(np.arange(N) >= N // 2, -0.3, 0.0))
    scan = lcc._scan_direction(neo, cfg)
    # The star is still flagged with each half's median removed, so the rule is silent. (The step is also scatter
    # within each half, which keeps the offset under the limit.)
    assert scan["variation_without_offset"]["active"] is True and scan["follows_scan_direction"] is False
    assert lcc.check_systematics_window(_star(neo, _ensemble(n=N)), cfg, tmp_path / "both").status == "pass"


def test_small_offset_or_few_visits_is_not_judged(cfg: Any) -> None:
    # A star that does not vary by the channel's thresholds has nothing to attribute
    assert lcc._scan_direction(_visits(0.0), cfg) is None
    # An offset below the limit does not fail a star that the thresholds flag for another reason
    quiet = _visits(0.01, extra_mag=np.where(np.arange(N) == 12, 0.12, 0.0))
    scan = lcc._scan_direction(quiet, cfg)
    if scan is not None:
        assert max(scan["offset_w1_sigma"], scan["offset_w2_sigma"]) < 5.0 and scan["follows_scan_direction"] is False
    # Three visits in a half are too few to compare the halves
    few = _visits(n=7)
    assert lcc._ir_variation(few, cfg)["active"] is True and lcc._scan_direction(few, cfg) is None


def test_vetting_rejects_the_star(tmp_path: Path, cfg: Any) -> None:
    score = ChannelScore(source_id="1", channel="ir_timedomain", raw_statistic=15.71, false_alarm_prob=8.7e-11, flagged=True, rank_score=3.4, summary="test")
    vetting = vet_target(_star(_visits(), _ensemble(n=N)), [score], cfg, tmp_path / "vet")
    assert {v.check: v.status for v in vetting}["systematics_window"] == "fail"
    tier, reason = assign_tier([score], vetting, cfg)
    assert tier == "Rejected" and reason is not None and "systematics_window" in reason
