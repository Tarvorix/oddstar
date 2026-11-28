"""Which catalogue entry is the star's own, and whether its 2MASS row can be trusted (config 1.17.0).

Gaia DR3 4120051454339127808 was flagged by `generic_outlier` for J-Ks and Ks-W3. Its 2MASS row has `cc_flg` ccc: a
long-period variable 4.6" away, twice as bright at Ks, is blended into it. The same neighbour is the only SIMBAD
object inside the old 5" match cone, so the star was also labelled with the neighbour's type LP*. Offline, no network.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from oddstar.config import load_config
from oddstar.fuse.engine import ARTIFACT_INTEGRITY_CHECKS, assign_tier
from oddstar.io import live_survey as ls
from oddstar.schemas import ChannelScore
from oddstar.vet.common import simbad_lookup, simbad_note
from oddstar.vet.engine import vet_target
from oddstar.vet.ir_checks import check_tmass_quality

# The two 2MASS rows IRSA returns within 10" of the star's J2000 position (fp_psc)
TARGET_ROW = {"designation": "17384299-1916561", "ra": "264.679125", "dec": "-19.282253", "j_m": "11.264", "h_m": "9.471", "k_m": "9.037",
              "j_msigcom": "0.029", "h_msigcom": "0.073", "k_msigcom": "0.199", "ph_qual": "AAC", "rd_flg": "211", "bl_flg": "111", "cc_flg": "ccc"}
NEIGHBOUR_ROW = {"designation": "17384282-1916599", "ra": "264.678451", "dec": "-19.283325", "j_m": "9.899", "h_m": "8.719", "k_m": "8.309",
                 "j_msigcom": "0.024", "h_msigcom": "0.026", "k_msigcom": "0.026", "ph_qual": "EAA", "rd_flg": "211", "bl_flg": "111", "cc_flg": "00c"}
RA2000, DEC2000 = 264.679162, -19.282218


@pytest.fixture(scope="module")
def cfg() -> Any:
    return load_config()[0]


def _live_star(rec: dict[str, Any] | None, status: str = "ok") -> dict[str, Any]:
    va: dict[str, Any] = {"query_status": {"tmass_psc": status}}
    if rec is not None:
        va["tmass_psc"] = rec
    return {"source_id": "4120051454339127808", "ra_deg": 264.6791594, "dec_deg": -19.2822264, "live_enriched": True,
            "lightcurves": {}, "allwise": {}, "vetting_archive": va}


def test_simbad_neighbour_does_not_lend_its_type() -> None:
    cone = [{"main_id": "2MASS J17384282-1916599", "otype_txt": "LP*", "sep_arcsec": 4.611}]
    got = ls.assign_simbad_entry(cone, [], 1.0)
    assert got["own"] is None and got["matched_by"] is None
    assert got["neighbours"] == [{"main_id": "2MASS J17384282-1916599", "otype": "LP*", "sep_arcsec": 4.611}]


def test_simbad_identifier_match_wins_over_distance() -> None:
    """A high proper motion star can sit arcseconds from its SIMBAD place; the Gaia DR3 identifier still names it."""
    cone = [{"main_id": "V* XX Tst", "otype_txt": "RR*", "sep_arcsec": 0.4}, {"main_id": "LHS 9999", "otype_txt": "PM*", "sep_arcsec": 3.2}]
    got = ls.assign_simbad_entry(cone, [{"main_id": "LHS 9999", "otype_txt": "PM*"}], 1.0)
    assert got["own"]["main_id"] == "LHS 9999" and got["matched_by"] == "identifier"
    assert [n["main_id"] for n in got["neighbours"]] == ["V* XX Tst"]


def test_simbad_position_match_inside_the_radius_only() -> None:
    near = [{"main_id": "TYC 1-1-1", "otype_txt": "*", "sep_arcsec": "0.31"}]
    assert ls.assign_simbad_entry(near, [], 1.0)["matched_by"] == "position"
    far = [{"main_id": "TYC 1-1-1", "otype_txt": "*", "sep_arcsec": "1.31"}]
    assert ls.assign_simbad_entry(far, [], 1.0)["own"] is None
    assert ls.assign_simbad_entry([], [], 1.0) == {"own": None, "matched_by": None, "neighbours": []}


def test_simbad_note_names_the_neighbour() -> None:
    star = {"live_enriched": True, "simbad_type": None,
            "vetting_archive": {"query_status": {"simbad": "ok"}, "simbad_entry": False,
                                "simbad_neighbours": [{"main_id": "2MASS J17384282-1916599", "otype": "LP*", "sep_arcsec": 4.611}]}}
    sim = simbad_lookup(star)
    assert sim["evaluated"] and sim["simbad_type"] is None and sim["entry"] is False
    note = simbad_note(sim)
    assert note.startswith("SIMBAD: no entry") and "LP*" in note and "another star" in note


def test_tmass_record_keeps_flags_and_neighbour_ratio() -> None:
    rec = ls.tmass_psc_record([NEIGHBOUR_ROW, TARGET_ROW], RA2000, DEC2000, 1.0)
    assert rec is not None and rec["designation"] == "17384299-1916561" and rec["cc_flg"] == "ccc" and rec["ph_qual"] == "AAC"
    assert rec["sep_arcsec"] < 0.3
    (nb,) = rec["neighbours"]
    assert nb["designation"] == "17384282-1916599" and 4.4 < nb["sep_arcsec"] < 4.9
    assert nb["k_flux_ratio"] == pytest.approx(1.955, abs=0.01)
    # no row within the match radius: the neighbour alone is not the star
    assert ls.tmass_psc_record([NEIGHBOUR_ROW], RA2000, DEC2000, 1.0) is None
    # a reader that turned the clean flag "000" into the number 0 still yields three characters
    clean = ls.tmass_psc_record([{**TARGET_ROW, "cc_flg": 0}], RA2000, DEC2000, 1.0)
    assert clean is not None and clean["cc_flg"] == "000"


def test_tmass_quality_fails_on_confusion_in_a_colour_band(cfg: Any, tmp_path: Path) -> None:
    rec = ls.tmass_psc_record([NEIGHBOUR_ROW, TARGET_ROW], RA2000, DEC2000, 1.0)
    r = check_tmass_quality(_live_star(rec), cfg, tmp_path)
    assert r.status == "fail" and r.metrics["contaminated_bands"] == ["J", "Ks"]
    assert "cc_flg=ccc" in r.note and "1.96 x the Ks flux" in r.note


def test_tmass_quality_passes_clean_row_and_ignores_h(cfg: Any, tmp_path: Path) -> None:
    clean = ls.tmass_psc_record([{**TARGET_ROW, "cc_flg": "000", "ph_qual": "AAA"}], RA2000, DEC2000, 1.0)
    assert check_tmass_quality(_live_star(clean), cfg, tmp_path / "a").status == "pass"
    # H is in neither colour, so a flag in H alone does not fail the check
    h_only = ls.tmass_psc_record([{**TARGET_ROW, "cc_flg": "0c0"}], RA2000, DEC2000, 1.0)
    assert check_tmass_quality(_live_star(h_only), cfg, tmp_path / "b").status == "pass"
    # a bright neighbour next to a clean row is reported and does not decide
    with_nb = ls.tmass_psc_record([NEIGHBOUR_ROW, {**TARGET_ROW, "cc_flg": "000"}], RA2000, DEC2000, 1.0)
    r = check_tmass_quality(_live_star(with_nb), cfg, tmp_path / "c")
    assert r.status == "pass" and "not a veto" in r.note


def test_tmass_quality_without_a_row_is_not_evaluated(cfg: Any, tmp_path: Path) -> None:
    failed = check_tmass_quality(_live_star(None, "failed: ReadTimeout: x"), cfg, tmp_path / "a")
    assert failed.status == "not_evaluated" and "tmass_psc=failed" in failed.note
    none = check_tmass_quality(_live_star(None, "no_coverage"), cfg, tmp_path / "b")
    assert none.status == "not_evaluated" and "no 2MASS point source" in none.note
    no_flag = ls.tmass_psc_record([{**TARGET_ROW, "cc_flg": ""}], RA2000, DEC2000, 1.0)
    assert check_tmass_quality(_live_star(no_flag), cfg, tmp_path / "c").status == "not_evaluated"


def test_tmass_quality_on_a_fixture_uses_the_explicit_flag(cfg: Any, tmp_path: Path) -> None:
    assert check_tmass_quality({"source_id": "1", "2mass_clean": True}, cfg, tmp_path / "a").status == "pass"
    assert check_tmass_quality({"source_id": "1", "2mass_clean": False}, cfg, tmp_path / "b").status == "fail"
    assert check_tmass_quality({"source_id": "1"}, cfg, tmp_path / "c").status == "not_evaluated"


def _outlier_score(contrib: dict[str, float]) -> ChannelScore:
    return ChannelScore(source_id="4120051454339127808", channel="generic_outlier", raw_statistic=8.7, false_alarm_prob=9e-7,
                        flagged=True, rank_score=6.0, summary="Outlier", feature_contributions=contrib)


def test_outlier_driven_by_a_2mass_colour_gets_the_check(cfg: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import oddstar.vet.engine as eng

    # ks_w3 also routes to the infrared suite, which is not under test here
    monkeypatch.setattr(eng, "run_ir_vetting", lambda star, cfg, out_dir: [])
    rec = ls.tmass_psc_record([NEIGHBOUR_ROW, TARGET_ROW], RA2000, DEC2000, 1.0)
    star = _live_star(rec)
    for contrib in ({"j_ks": 4.6}, {"ks_w3": -6.7}):
        score = _outlier_score(contrib)
        by = {v.check: v for v in vet_target(star, [score], cfg, tmp_path / next(iter(contrib)))}
        assert by["tmass_quality"].status == "fail"
        tier, why = assign_tier([score], list(by.values()), cfg)
        assert tier == "Rejected" and "tmass_quality" in str(why)
    other = _outlier_score({"bp_rp": 3.9})
    assert "tmass_quality" not in {v.check for v in vet_target(star, [other], cfg, tmp_path / "bp")}
    assert "tmass_quality" in ARTIFACT_INTEGRITY_CHECKS
