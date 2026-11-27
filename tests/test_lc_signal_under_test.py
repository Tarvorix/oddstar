"""The light-curve checks are told which channel flagged the star (config 1.14.0).

A dip candidate in the detrend edge zone of a TESS sector guards a claimed optical dip: the running median can erase
a dip there, so "no dip found" must not pass. A star flagged for its infrared variation claims no optical dip. Before
1.14.0 one such TESS bin turned the infrared verdict of systematics_window, neighbour_signal and second_survey from
`pass` to `not_evaluated` (halo batch 5, Gaia DR3 3885323971121898880 and 3263448268991427712). Offline, no network.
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

from test_lc_vetting_live import live_star, reference_star, step_neowise, tess_sector

IR = {"ir_timedomain"}
DIP = {"optical_dips"}
EDGE_DIP_T = 2144.75  # a 6% dip over the first half day of the sector: the running median erases it


@pytest.fixture(scope="module")
def cfg() -> Any:
    return load_config()[0]


def _edge_sector(seed: int = 21) -> dict[str, Any]:
    return tess_sector(np.random.default_rng(seed), dip=0.06, dip_t=EDGE_DIP_T, dip_len=0.5)


def _ensemble(neo: dict[str, Any], rng: np.random.Generator, *, shared: bool = False) -> dict[str, Any]:
    tgt = -2.5 * np.log10(np.asarray(neo["w2_mjy"]) / np.median(neo["w2_mjy"]))
    dw2 = tgt if shared else rng.normal(0, 0.005, len(tgt))
    return {"status": "ok", "n_stars": 5, "ensemble_dw2_mag": [round(float(v), 4) for v in dw2], "ensemble_dw2_err_mag": [0.005] * len(tgt)}


def _ir_star(*, shared: bool = False, comparison: dict[str, Any] | None = None, sector: dict[str, Any] | None = None) -> dict[str, Any]:
    """A star whose W2 steps by 0.3 mag, with a TESS sector that holds an edge-zone dip candidate."""
    rng = np.random.default_rng(7)
    neo = step_neowise(rng)
    star = live_star(tess_sectors=[sector or _edge_sector()])
    star["neowise"] = dict(neo, comparison=comparison or _ensemble(neo, rng, shared=shared))
    return star


def test_edge_candidate_exists_in_the_test_sector(cfg: Any) -> None:
    a = lcc.analyze_tess_sector(_edge_sector(), cfg)
    assert a["summary"]["detrend_edge_zone"]["candidates"] and not a["summary"]["deepest_coincident"]["coincident_exceeds_min_depth"]


def test_systematics_window_keeps_the_infrared_verdict_for_an_infrared_flag(tmp_path: Path, cfg: Any) -> None:
    star = _ir_star()
    # Unknown signal, or a claimed optical dip: the edge-zone candidate still holds the check
    for name, sig in (("none", None), ("dip", DIP), ("both", IR | DIP)):
        res = lcc.check_systematics_window(star, cfg, tmp_path / name, sig)
        assert res.status == "not_evaluated" and res.note.startswith("A TESS dip candidate inside the detrend edge zone"), (name, res.note)
        assert res.metrics["edge_zone_reported_only"] is False
    # Infrared flag only: the NEOWISE frames were tested and passed, and no optical dip is claimed
    res = lcc.check_systematics_window(star, cfg, tmp_path / "ir", IR)
    assert res.status == "pass" and res.note.startswith(lcc.EDGE_REPORTED_ONLY), res.note
    assert res.evidence and Path(res.evidence).exists()
    assert res.metrics["signals"] == ["ir_timedomain"] and res.metrics["edge_zone_reported_only"] is True
    # The candidate is still on record: in the note and in the metrics
    assert "detrend edge zone" in res.note and res.metrics["tess"]["detrend_edge_zone_candidates"]
    assert res.metrics["tess"]["status"] == "not_evaluated" and res.metrics["neowise"]["status"] == "pass"


def test_infrared_flag_does_not_pass_without_an_infrared_test_and_fails_stay_fails(tmp_path: Path, cfg: Any) -> None:
    # The NEOWISE frames could not be tested: nothing carries a pass, with or without the signal
    too_few = {"status": "too_few_comparison_stars", "n_stars": 1, "query_log": []}
    res = lcc.check_systematics_window(_ir_star(comparison=too_few), cfg, tmp_path / "few", IR)
    assert res.status == "not_evaluated" and res.metrics["edge_zone_reported_only"] is False
    # The W2 step is shared by the field stars: fail
    res = lcc.check_systematics_window(_ir_star(shared=True), cfg, tmp_path / "shared", IR)
    assert res.status == "fail" and "scan/zero-point systematic" in res.note
    # A TESS event on a background excursion still fails the check of an infrared-flagged star
    bad = tess_sector(np.random.default_rng(3), dip=0.06, bkg_spike_t=2150.5)
    res = lcc.check_systematics_window(_ir_star(sector=bad), cfg, tmp_path / "bkg", IR)
    assert res.status == "fail" and "background excursion" in res.note


def test_neighbour_signal_keeps_the_infrared_verdict_for_an_infrared_flag(tmp_path: Path, cfg: Any) -> None:
    star = reference_star()  # the W2 brightening moves with the star: the NEOWISE part passes
    star["lightcurves"]["tess_sectors"] = [_edge_sector()]
    for name, sig in (("none", None), ("dip", DIP), ("both", IR | DIP)):
        res = lcc.check_neighbour_signal(star, cfg, tmp_path / name, sig)
        assert res.status == "not_evaluated" and "detrend edge zone" in res.note, (name, res.note)
    res = lcc.check_neighbour_signal(star, cfg, tmp_path / "ir", IR)
    assert res.status == "pass" and res.note.startswith(lcc.EDGE_REPORTED_ONLY), res.note
    assert "moves with the star" in res.note and res.metrics["tess"]["detrend_edge_zone_candidates"]
    assert res.metrics["edge_zone_reported_only"] is True
    # No NEOWISE residual vectors: the infrared part was not tested, so the candidate still holds the check
    bare = live_star(tess_sectors=[_edge_sector()])
    assert lcc.check_neighbour_signal(bare, cfg, tmp_path / "bare", IR).status == "not_evaluated"


def test_second_survey_leaves_an_unclaimed_dip_out(tmp_path: Path, cfg: Any) -> None:
    star = reference_star()
    star["lightcurves"]["tess_sectors"] = [_edge_sector()]
    for name, sig in (("none", None), ("dip", DIP), ("both", IR | DIP)):
        res = lcc.check_second_survey(star, cfg, tmp_path / name, sig)
        assert res.status == "not_evaluated" and "optical_dips:" in res.note, (name, res.note)
        assert set(res.metrics["contexts"]) == {"ir_timedomain", "optical_dips"} and res.metrics["contexts_not_under_test"] == []
    res = lcc.check_second_survey(star, cfg, tmp_path / "ir", IR)
    assert res.status == "pass" and res.metrics["optical_response"] == "dimming_with_ir_brightening"
    assert set(res.metrics["contexts"]) == {"ir_timedomain"} and res.metrics["contexts_not_under_test"] == ["optical_dips"]
    # A star flagged for a dip keeps its infrared context: an infrared variation in the data is always tested
    res = lcc.check_second_survey(reference_star(), cfg, tmp_path / "dip_only", DIP)
    assert res.status == "pass" and set(res.metrics["contexts"]) == {"ir_timedomain"}


def _score(channel: str, flagged: bool) -> ChannelScore:
    return ChannelScore(source_id="5628404318169472", channel=channel, raw_statistic=9.0 if flagged else 0.0,
                        false_alarm_prob=1e-6 if flagged else 0.5, flagged=flagged, rank_score=1.0, summary="test")


def test_vetting_passes_the_flagged_channels_to_the_checks(tmp_path: Path, cfg: Any) -> None:
    rng = np.random.default_rng(9)
    star = reference_star()
    star["lightcurves"]["tess_sectors"] = [_edge_sector()]
    star["neowise"]["comparison"] = _ensemble(star["neowise"], rng)

    def by_check(scores: list[ChannelScore], name: str) -> dict[str, str]:
        return {v.check: v.status for v in vet_target(star, scores, cfg, tmp_path / name)}

    # Flagged for its infrared variation only (one-star mode evaluates the dip channel too, unflagged)
    ir = by_check([_score("ir_timedomain", True), _score("optical_dips", False)], "ir")
    assert ir["systematics_window"] == ir["neighbour_signal"] == ir["second_survey"] == "pass"
    # The TESS-only checks are unchanged: the candidate keeps them open
    assert ir["pipeline_agreement"] == ir["sso_crossing"] == "not_evaluated"
    # Flagged for a dip as well, or flagged by no channel: the candidate holds every detrend-based check
    for name, scores in (("both", [_score("ir_timedomain", True), _score("optical_dips", True)]),
                         ("neither", [_score("ir_timedomain", False), _score("optical_dips", False)])):
        got = by_check(scores, name)
        assert got["systematics_window"] == got["neighbour_signal"] == got["second_survey"] == "not_evaluated", (name, got)
