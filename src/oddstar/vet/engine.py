"""Unified vetting orchestrator mapping channels/features to check suites."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from oddstar.config import PipelineConfig
from oddstar.schemas import ChannelScore, VettingResult
from oddstar.vet.ir_checks import check_evolved, check_tmass_quality, check_xmatch_integrity, run_ir_vetting
from oddstar.vet.lc_checks import check_known_variable, run_lc_vetting
from oddstar.vet.radio_checks import run_radio_vetting
from oddstar.vet.spectral_checks import run_spectral_vetting
from oddstar.vet.underluminous_checks import check_metallicity, run_underluminous_vetting
from oddstar.vet.vanishing_checks import run_vanishing_vetting


def vet_target(
    star_or_cadence: dict[str, Any],
    scores: list[ChannelScore],
    cfg: PipelineConfig,
    out_dir: Path,
) -> list[VettingResult]:
    """Run every applicable vetting check for the channels that flagged or evaluated the target."""
    out_dir.mkdir(parents=True, exist_ok=True)
    flagged_channels = {s.channel for s in scores if s.flagged}
    evaluated_channels = {s.channel for s in scores}
    target_channels = flagged_channels or evaluated_channels

    results_by_name: dict[str, VettingResult] = {}

    def _merge(items: list[VettingResult]) -> None:
        for item in items:
            # Preserve fail > not_evaluated > pass if multiple channels invoke same check
            prev = results_by_name.get(item.check)
            if prev is None:
                results_by_name[item.check] = item
            elif item.status == "fail":
                results_by_name[item.check] = item
            elif item.status == "not_evaluated" and prev.status == "pass":
                results_by_name[item.check] = item

    if "ir_excess" in target_channels:
        _merge(run_ir_vetting(star_or_cadence, cfg, out_dir))
    if "ir_timedomain" in target_channels or "optical_dips" in target_channels:
        # The checks are told which light-curve channel flagged the star, so that a guard for a claimed optical dip
        # does not hold up the verdict on an infrared variation. Nothing flagged: every context the data hold is tested.
        lc_signals = (flagged_channels & {"ir_timedomain", "optical_dips"}) or None
        _merge(run_lc_vetting(star_or_cadence, cfg, out_dir, lc_signals))
    if "ir_timedomain" in target_channels:
        # A luminous giant varies in the infrared by tenths of a magnitude over months to years (long-period and
        # semi-regular variables). Until config 1.7.0 this route ran the six light-curve checks only, and such a
        # star could reach Tier B.
        _merge([check_evolved(star_or_cadence, cfg, out_dir)])
    if "radio_narrowband" in target_channels:
        _merge(run_radio_vetting(star_or_cadence, cfg, out_dir))
    if "underluminous" in target_channels:
        _merge(run_underluminous_vetting(star_or_cadence, cfg, out_dir))
    if "spectral_lines" in target_channels:
        _merge(run_spectral_vetting(star_or_cadence, cfg, out_dir))
    if "vanishing" in target_channels:
        _merge(run_vanishing_vetting(star_or_cadence, cfg, out_dir))
    if "generic_outlier" in target_channels:
        # Section 6 / L003: always run xmatch, variable, metallicity, and evolved checks on photometric/color outliers,
        # and only run modality-specific suites when their underlying observational data exist.
        _merge(
            [
                check_xmatch_integrity(star_or_cadence, cfg, out_dir),
                check_known_variable(star_or_cadence, cfg, out_dir),
                check_metallicity(star_or_cadence, cfg, out_dir),
                check_evolved(star_or_cadence, cfg, out_dir),
            ]
        )
        outlier_scores = [s for s in scores if s.channel == "generic_outlier"]
        driver_min = float(cfg.vetting["outlier_driver_min_abs_contribution"])
        drivers = set()
        for os_score in outlier_scores:
            for feat, contrib in os_score.feature_contributions.items():
                if abs(contrib) >= driver_min:
                    drivers.add(feat)
        if any(k in drivers for k in ("chi_w4", "w4_ratio", "chi_w3", "ks_w3", "w3_w4")):
            _merge(run_ir_vetting(star_or_cadence, cfg, out_dir))
        if any(k in drivers for k in ("j_ks", "ks_w3")):
            # Both colours use the 2MASS row, so its own contamination flags are read first (since 1.17.0)
            _merge([check_tmass_quality(star_or_cadence, cfg, out_dir)])
        has_lc_or_ir = bool(
            star_or_cadence.get("lightcurves", {}).get("tess_flux_qlp")
            or star_or_cadence.get("lightcurves", {}).get("tess_sectors")
            or star_or_cadence.get("lightcurves", {}).get("ztf_flux")
            or star_or_cadence.get("neowise", {}).get("w2_mjy")
        )
        if has_lc_or_ir and any(k in drivers for k in ("dip_snr", "ir_var_chi2")):
            _merge(run_lc_vetting(star_or_cadence, cfg, out_dir))
        if "delta_m_sigma" in drivers:
            _merge(run_underluminous_vetting(star_or_cadence, cfg, out_dir))
        if "spec_line_snr" in drivers and star_or_cadence.get("spectra", {}).get("flux_exp1"):
            _merge(run_spectral_vetting(star_or_cadence, cfg, out_dir))
        if "vanished_margin" in drivers and star_or_cadence.get("vanishing_data"):
            _merge(run_vanishing_vetting(star_or_cadence, cfg, out_dir))

    return list(results_by_name.values())
