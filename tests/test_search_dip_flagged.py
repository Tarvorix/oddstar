"""A dip measured in cadences the TESS images flag fails systematics_window (config 1.19.0).

Regression for Gaia DR3 2313527259757898240 and 4603809877338824064 (halo batch 9, run
`v1180-halo-b9a-optical_dips`): the search flagged a 3.4% box of 24 hours in TESS sector 29 and a 3.2% box of 6 hours
in sector 53. Every image cadence of both boxes carries quality flag 2048 (stray light from Earth or Moon). The QLP
light curve the search reads has its own quality flag, which kept most of those cadences; the vetting photometry
leaves flagged cadences out, so neither box was in a vetted bin, five checks were `not_evaluated` and both stars
stayed at Tier C. In one-star mode both were then called Explained by their low metallicity, which says nothing about
a dip. Offline: every image here is synthetic.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest

from oddstar.config import load_config
from oddstar.fuse.engine import assign_tier
from oddstar.io import optical_timeseries as ot
from oddstar.schemas import ChannelScore, VettingResult
from oddstar.vet import lc_checks as lcc
from oddstar.vet.engine import vet_target

from test_lc_vetting_live import live_star

X0, Y0 = 6.2, 5.9
STAR_FLUX = 700.0
FLAG_FROM, FLAG_TO = 1345.4, 1347.4  # the last two days of the first orbit: stray light, flagged in the images
BOX_T, BOX_HOURS, DEPTH = 1346.4, 24.0, 0.034
SEARCH_DIP = {"sector": 1, "btjd": BOX_T, "depth": DEPTH, "duration_hours": BOX_HOURS, "snr": 127.1}


@pytest.fixture(scope="module")
def cfg() -> Any:
    return load_config()[0]


def _sector(*, flags: bool = True, record_flags: bool = True, seed: int = 11) -> dict[str, Any]:
    """Sector 1 as the pipeline builds it, from a synthetic 13 x 13 pixel cube with a 30-minute cadence.

    One star of 700 units on a background of 150 units per pixel. In the last two days of the first orbit the
    background climbs steeply and the images carry quality flag 2048. The first extraction (the one the search reads)
    keeps those cadences and loses 3.4% of the star's flux in the box; the second leaves flagged cadences out.
    """
    rng = np.random.default_rng(seed)
    t = np.concatenate([np.arange(1339.8, 1347.4, 1 / 48), np.arange(1349.6, 1358.6, 1 / 48)])
    yy, xx = np.mgrid[0:13, 0:13]
    psf = np.exp(-0.5 * ((xx - X0) ** 2 + (yy - Y0) ** 2) / 0.8**2)
    psf *= STAR_FLUX / psf.sum()
    stray = (t >= FLAG_FROM) & (t <= FLAG_TO)
    base = 150.0 + np.where(stray, 4000.0 * (t - FLAG_FROM) ** 2, 0.0)
    cube = base[:, None, None] + rng.normal(0.0, 1.5, (len(t), 13, 13)) + psf[None]
    q = np.where(stray & flags, 2048, 0)
    every = ot.cube_photometry(t, cube, np.zeros(len(t), dtype=int), X0, Y0)
    assert every is not None
    in_box = np.abs(every["time"] - BOX_T) <= 0.5 * BOX_HOURS / 24.0
    f_q = every["flux"] * np.where(in_box, 1.0 - DEPTH, 1.0)
    ph = ot.cube_photometry(t, cube, q, X0, Y0)
    assert ph is not None
    if not record_flags:
        for key in ("quality_flagged_runs", "image_cadence_days"):
            ph.pop(key)
    rec = ot.tess_sector_record(1, every["time"], f_q, ph)
    assert isinstance(rec, dict)
    return rec


def test_runs_of_flagged_cadences() -> None:
    t = np.asarray([0.0, 1.0, 2.0, 3.0, np.nan, 4.0, 5.0, 6.0])
    q = np.asarray([0, 2048, 2048, 0, 2048, 32, 0, 2048 | 4096])
    assert ot.quality_flagged_runs(t, q) == [[1.0, 2.0, 2, 2048], [4.0, 4.0, 1, 32], [6.0, 6.0, 1, 6144]]
    assert ot.quality_flagged_runs(t, np.zeros(len(t), dtype=int)) == []
    # a change of the flag value starts a new run
    assert ot.quality_flagged_runs(np.arange(5.0), np.asarray([2048, 2048, 2176, 2176, 0])) == [[0.0, 1.0, 2, 2048], [2.0, 3.0, 2, 2176]]
    rec = _sector()
    (run,) = rec["quality_flagged_runs"]
    assert run[0] == pytest.approx(FLAG_FROM, abs=0.03) and run[1] == pytest.approx(FLAG_TO, abs=0.03)
    assert run[2] == 96 and run[3] == 2048 and rec["image_cadence_days"] == pytest.approx(1 / 48, abs=1e-4)
    # the photometry leaves those cadences out
    assert not any(FLAG_FROM + 0.02 < x < FLAG_TO for x in rec["time_btjd"])


def test_box_in_flagged_cadences(cfg: Any) -> None:
    lc = {"tess_sectors": [_sector()], "search_dip": SEARCH_DIP}
    gap = lcc.search_dip_gap(lc, cfg)
    assert gap is not None and gap["box_coverage"] == 0.0  # the box is in no vetted bin
    fl = lcc.search_dip_flagged(lc, cfg)
    assert fl is not None and fl["verdict"] == "flagged" and fl["flagged_frac"] == 1.0 and fl["flags"] == 2048
    assert fl["n_flagged_cadences"] == 48  # the 24 hours of the box at a 30-minute cadence
    assert fl["limit_frac"] == 0.5 and "stray light from Earth or Moon" in fl["note"] and "sector 1" in fl["note"]
    # Half an hour of the box in flagged cadences: under the limit
    early = dict(SEARCH_DIP, btjd=FLAG_FROM - 0.47)
    part = lcc.search_dip_flagged({"tess_sectors": [_sector()], "search_dip": early}, cfg)
    assert part is not None and part["verdict"] == "not_flagged" and 0.0 < part["flagged_frac"] < 0.1
    # A box in the other orbit, far from any flag
    clear = lcc.search_dip_flagged({"tess_sectors": [_sector()], "search_dip": dict(SEARCH_DIP, btjd=1353.0)}, cfg)
    assert clear is not None and clear["verdict"] == "not_flagged" and clear["flagged_frac"] == 0.0 and clear["flags"] == 0
    # Images without a flag over the same stretch
    unflagged = lcc.search_dip_flagged({"tess_sectors": [_sector(flags=False)], "search_dip": SEARCH_DIP}, cfg)
    assert unflagged is not None and unflagged["verdict"] == "not_flagged"


def test_flags_not_known(cfg: Any) -> None:
    assert lcc.search_dip_flagged({"tess_sectors": [_sector()]}, cfg) is None
    other = lcc.search_dip_flagged({"tess_sectors": [_sector()], "search_dip": dict(SEARCH_DIP, sector=2)}, cfg)
    assert other is not None and other["verdict"] == "not_known" and "not among the vetting light curves" in other["note"]
    # A record made before 1.19.0 holds no flags: "not known", never "none flagged"
    old = lcc.search_dip_flagged({"tess_sectors": [_sector(record_flags=False)], "search_dip": SEARCH_DIP}, cfg)
    assert old is not None and old["verdict"] == "not_known" and old["flagged_frac"] is None


def test_systematics_window_fails_the_dip_in_flagged_cadences(tmp_path: Path, cfg: Any) -> None:
    res = lcc.check_systematics_window(live_star(tess_sectors=[_sector()], search_dip=SEARCH_DIP), cfg, tmp_path / "sys")
    assert res.status == "fail" and res.note.startswith("Flagged images, not a measurement of the star: the dip the search flagged (sector 1")
    assert res.evidence and Path(res.evidence).exists()
    assert res.metrics["search_dip_flagged"]["verdict"] == "flagged" and res.metrics["search_dip_gap"] is not None
    # Without the flags in the record the check stays open, as it did before 1.19.0
    held = lcc.check_systematics_window(live_star(tess_sectors=[_sector(record_flags=False)], search_dip=SEARCH_DIP), cfg, tmp_path / "held")
    assert held.status == "not_evaluated" and "is not in the light curves loaded for vetting" in held.note
    # The same sector with the search's box in good cadences is not failed by the flags elsewhere
    good = lcc.check_systematics_window(live_star(tess_sectors=[_sector()], search_dip=dict(SEARCH_DIP, btjd=1353.0)), cfg, tmp_path / "good")
    assert good.metrics["search_dip_flagged"]["verdict"] == "not_flagged" and not good.note.startswith("Flagged images")


def test_vetting_rejects_the_star_instead_of_leaving_it_open(tmp_path: Path, cfg: Any) -> None:
    score = ChannelScore(source_id="1", channel="optical_dips", raw_statistic=127.1, false_alarm_prob=1e-12, flagged=True, rank_score=12.0, summary="test")
    vetting = vet_target(live_star(tess_sectors=[_sector()], search_dip=SEARCH_DIP), [score], cfg, tmp_path / "vet")
    assert {v.check: v.status for v in vetting}["systematics_window"] == "fail"
    tier, reason = assign_tier([score], vetting, cfg)
    assert tier == "Rejected" and reason is not None and "systematics_window" in reason
    before = vet_target(live_star(tess_sectors=[_sector(record_flags=False)], search_dip=SEARCH_DIP), [score], cfg, tmp_path / "before")
    assert assign_tier([score], before, cfg)[0] == "C"


def test_low_metallicity_explains_only_a_colour_or_luminosity_flag(cfg: Any) -> None:
    def score(channel: str) -> ChannelScore:
        return ChannelScore(source_id="1", channel=channel, raw_statistic=9.0, false_alarm_prob=1e-9, flagged=True, rank_score=9.0, summary="test")

    subdwarf = VettingResult(check="metallicity", status="fail", note="[Fe/H]=-1.59 dex (subdwarf below -1.0)")
    open_hole = VettingResult(check="pipeline_agreement", status="not_evaluated", note="not evaluated for the flagged dip")
    # A place off the colour-luminosity locus is what a metal-poor subdwarf explains
    for channels in (["generic_outlier"], ["underluminous"], ["underluminous", "generic_outlier"]):
        tier, reason = assign_tier([score(c) for c in channels], [subdwarf, open_hole], cfg)
        assert tier == "Explained" and reason is not None and "metallicity" in reason
    # It does not explain a dip, an infrared signal, a line, a radio tone or a vanished source flagged on the same star
    for channel in ("optical_dips", "ir_excess", "ir_timedomain", "spectral_lines", "radio_narrowband", "vanishing"):
        for channels in ([channel], [channel, "generic_outlier"]):
            tier, reason = assign_tier([score(c) for c in channels], [subdwarf, open_hole], cfg)
            assert tier == "C" and reason is None, (channels, tier, reason)
    # Another failed check still explains the star
    variable = VettingResult(check="known_variable", status="fail", note="eclipsing binary")
    assert assign_tier([score("optical_dips"), score("generic_outlier")], [subdwarf, variable], cfg)[0] == "Explained"
