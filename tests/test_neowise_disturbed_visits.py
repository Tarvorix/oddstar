"""An infrared variation that rests on visits in which the field stars do not hold still fails systematics_window
(config 1.19.0).

Regression for Gaia DR3 3640829453104176256 (halo batch 9, run `v1180-halo-b9a-ir_timedomain`): flagged for a W2
trend (slope S/N 4.32, limit 4.0) over 22 NEOWISE visits. The trend is the last visit of the mission (2024.50), where
W2 is 0.23 mag fainter than the median. In that visit the ten comparison stars are at -1.39 +/- 0.77 mag in W2 and
-0.47 mag in W1: the frames do not fix the photometric scale. Without the visit the star is not flagged (slope S/N
2.68, chi2 W2 1.27). The check passed, because the ensemble moved the other way (r = -0.705) and its large error kept
its reduced chi-square at 1.31. Offline: every light curve here is synthetic.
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

N = 22


@pytest.fixture(scope="module")
def cfg() -> Any:
    return load_config()[0]


def _one_visit(drop_mag: float = 0.23, seed: int = 5) -> dict[str, Any]:
    """22 visits of a steady star with 1.5 per cent errors; the last visit is `drop_mag` fainter in W2 only."""
    rng = np.random.default_rng(seed)
    mjd = 56684.7 + np.arange(N) * 181.4
    m = rng.normal(0.0, 0.01, N)
    m[-1] += drop_mag
    w2 = 1.3 * 10 ** (-0.4 * m)
    w1 = 2.35 * 10 ** (-0.4 * rng.normal(0.0, 0.01, N))
    return {"mjd": mjd.tolist(), "w1_mjy": w1.tolist(), "w2_mjy": w2.tolist(), "w1_err_mjy": (w1 * 0.015).tolist(), "w2_err_mjy": (w2 * 0.015).tolist()}


def _ensemble(offsets: dict[int, tuple[float, float]] | None = None, n: int = N, seed: int = 9) -> dict[str, Any]:
    """A quiet comparison ensemble (5 mmag) on the visit grid; `offsets` puts (offset, error) on chosen visits."""
    rng = np.random.default_rng(seed)
    ens = rng.normal(0.0, 0.005, n)
    err = np.full(n, 0.02)
    for i, (off, e) in (offsets or {}).items():
        ens[i], err[i] = off, e
    return {"status": "ok", "n_stars": 10, "ensemble_dw2_mag": [round(float(v), 4) for v in ens], "ensemble_dw2_err_mag": [round(float(v), 4) for v in err]}


def _star(neo: dict[str, Any], comp: dict[str, Any]) -> dict[str, Any]:
    star = live_star()
    star["neowise"] = dict(neo, comparison=comp)
    return star


def test_variation_of_one_visit_with_a_disturbed_field_fails(tmp_path: Path, cfg: Any) -> None:
    neo = _one_visit()
    assert lcc._ir_variation(neo, cfg)["active"] is True
    # The comparison stars are off by more than a magnitude in that visit and disagree with each other
    res = lcc.check_systematics_window(_star(neo, _ensemble({N - 1: (-1.39, 0.77)})), cfg, tmp_path / "bad")
    assert res.status == "fail" and "disturbed frames, not the star" in res.note and res.evidence and Path(res.evidence).exists()
    m = res.metrics["neowise"]["metrics"]
    (visit,) = m["disturbed_visits"]
    assert visit["visit"] == N - 1 and visit["ensemble_dw2_mag"] == -1.39 and visit["ensemble_dw2_err_mag"] == 0.77
    assert m["disturbed_limit_mag"] == pytest.approx(0.5 * m["target_w2_amp_mag"], abs=1e-3)
    assert m["variation_without_disturbed"]["active"] is False and m["variation_without_disturbed"]["n_visits"] == N - 1
    # The old tests do not catch it: the ensemble moves the other way and its error keeps its chi-square low
    assert m["target_ensemble_pearson_r"] < 0 and m["ensemble_reduced_chi2"] < cfg.channels["ir_timedomain"]["reduced_chi2_threshold"]
    # Scatter alone (the stars disagree, their median happens to sit near zero) disturbs the visit too
    scatter = lcc.check_systematics_window(_star(neo, _ensemble({N - 1: (0.01, 0.4)})), cfg, tmp_path / "scatter")
    assert scatter.status == "fail" and "disturbed frames" in scatter.note


def test_quiet_field_or_lasting_variation_passes(tmp_path: Path, cfg: Any) -> None:
    neo = _one_visit()
    # The same one-visit change with the field stars steady in that visit: not shared, and nothing to remove
    quiet = lcc.check_systematics_window(_star(neo, _ensemble()), cfg, tmp_path / "quiet")
    assert quiet.status == "pass" and "not shared by field stars" in quiet.note
    assert quiet.metrics["neowise"]["metrics"]["disturbed_visits"] == []
    # A disturbed visit elsewhere does not touch a change that the steady visits show
    other = lcc.check_systematics_window(_star(neo, _ensemble({3: (0.9, 0.5)})), cfg, tmp_path / "other")
    assert other.status == "pass" and "stays without" in other.note
    assert other.metrics["neowise"]["metrics"]["variation_without_disturbed"]["active"] is True
    # A step that lasts half the mission stays when its one disturbed visit is left out
    step = step_neowise(np.random.default_rng(2))
    n = len(step["mjd"])
    lasting = lcc.check_systematics_window(_star(step, _ensemble({n - 1: (-1.2, 0.7)}, n=n)), cfg, tmp_path / "step")
    assert lasting.status == "pass" and len(lasting.metrics["neowise"]["metrics"]["disturbed_visits"]) == 1


def test_too_few_steady_visits_is_not_evaluated(tmp_path: Path, cfg: Any) -> None:
    neo = _one_visit()
    min_visits = int(cfg.channels["ir_timedomain"]["min_visits"])
    # all but (min_visits - 1) visits disturbed, by scatter only so the tests of the whole ensemble stay silent
    bad = {i: (0.0, 0.6) for i in range(min_visits - 1, N)}
    res = lcc.check_systematics_window(_star(neo, _ensemble(bad)), cfg, tmp_path / "few")
    assert res.status == "not_evaluated" and "too few other visits" in res.note


def test_vetting_rejects_the_star(tmp_path: Path, cfg: Any) -> None:
    score = ChannelScore(source_id="1", channel="ir_timedomain", raw_statistic=4.32, false_alarm_prob=0.006, flagged=True, rank_score=2.2, summary="test")
    vetting = vet_target(_star(_one_visit(), _ensemble({N - 1: (-1.39, 0.77)})), [score], cfg, tmp_path / "vet")
    assert {v.check: v.status for v in vetting}["systematics_window"] == "fail"
    tier, reason = assign_tier([score], vetting, cfg)
    assert tier == "Rejected" and reason is not None and "systematics_window" in reason
