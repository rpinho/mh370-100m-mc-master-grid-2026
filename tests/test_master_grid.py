"""Unit and scientific invariant tests for mh370_100m_mc_master_grid (R1 -> R2 regression suite)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from mh370_100m.arc_grid import BLOCK_CELLS, ND, NS, CurvilinearSeventhArc, resolve_data_root
from mh370_100m.mc_engine import (
    aggregate_to_10x10_blocks,
    condition_on_failed_searches,
    run_unified_hypothesis_ledger,
)

ROOT = Path(__file__).resolve().parents[1]
DOC_KML = resolve_data_root() / "mh370_joint_target_pinpoint/data/raw/armada/doc.kml"


def test_arc_curvilinear_roundtrip():
    arc = CurvilinearSeventhArc(DOC_KML)
    s_in = np.array([-200.0, -100.0, 0.0, 150.0, 400.0])
    d_in = np.array([-60.0, 0.0, 15.0, 55.0, 110.0])
    lat, lon = arc.sd_to_latlon(s_in, d_in)
    s_out, d_out = arc.latlon_to_sd(lat, lon)
    assert np.max(np.abs(s_out - s_in)) < 2.0, f"Along-arc roundtrip error: {np.abs(s_out - s_in)}"
    assert np.max(np.abs(d_out - d_in)) < 1.2, f"Cross-arc roundtrip error: {np.abs(d_out - d_in)}"


def test_negative_evidence_conditioning_invariants():
    rng = np.random.default_rng(42)
    prior = rng.uniform(0.1, 2.0, size=(20, 10))
    pod = rng.uniform(0.0, 0.95, size=(20, 10))
    post, pdet = condition_on_failed_searches(prior, pod)
    p_norm = prior / prior.sum()
    assert abs(post.sum() - 1.0) < 1e-12
    assert abs(pdet - float(np.sum(p_norm * pod))) < 1e-12
    post0, pdet0 = condition_on_failed_searches(prior, np.zeros_like(pod))
    assert pdet0 == 0.0
    assert np.allclose(post0, p_norm)
    pod_full = np.zeros_like(pod)
    pod_full[:5, :] = 1.0
    post_f, _ = condition_on_failed_searches(prior, pod_full)
    assert float(post_f[:5, :].max()) == 0.0


def test_block_aggregation_conservation():
    rng = np.random.default_rng(7)
    arr = rng.random((NS, ND))
    arr /= arr.sum()
    blk = aggregate_to_10x10_blocks(arr, "sum")
    assert blk.shape == (NS // BLOCK_CELLS, ND // BLOCK_CELLS)
    assert abs(float(blk.sum()) - 1.0) < 1e-12


def test_unified_ledger_simplex_and_bounds():
    res = run_unified_hypothesis_ledger(0.75, 0.15, 0.70, n_draws=20_000, seed=123)
    meds = res["median_shares_pct"]
    assert 95.0 <= sum(meds.values()) <= 105.0
    assert meds["H4_WSPR_Northern_NullFalsified"] < 0.05


def test_saved_100m_results_schema_and_controls():
    res_path = ROOT / "results/master_grid_results.json"
    if not res_path.exists():
        pytest.skip("Run mc_engine first")
    data = json.load(open(res_path))
    assert data["mc_total_samples"] == 100_000_000
    assert data["synthetic_controls"]["all_passed"] is True
    assert len(data["top10_priority_squares_baseline"]) == 10
    assert len(data["top10_priority_squares_viirs_full"]) == 10
    pdet = data["p_det_total_summary"]["baseline_ForkAB_75_25_VIIRS_OFF"]["P_det_ALL_terrain_degraded"]
    assert 0.10 < pdet < 0.99
    pdet_flat = data["p_det_total_summary"]["baseline_ForkAB_75_25_VIIRS_OFF"]["P_det_ALL_flat_POD_naive"]
    assert pdet_flat >= pdet


def test_b1_zero_truncation_regression():
    """R1 Fix B1: Likelihood-weighted out-of-grid mass must be < 0.5% for both Fork A and Fork B."""
    res_path = ROOT / "results/master_grid_results.json"
    if not res_path.exists():
        pytest.skip("Run mc_engine first")
    data = json.load(open(res_path))
    assert data["dropped_fork_b_weight_frac"] < 0.005, f"Fork B truncation too high: {data['dropped_fork_b_weight_frac']}"
    assert data["dropped_fork_a_weight_frac"] < 0.005, f"Fork A truncation too high: {data['dropped_fork_a_weight_frac']}"


def test_b2_pixel_level_atsb_oi18_jensen_consistency():
    """R1 Fix B2: Pixel-level pod_atsb_oi18 must never exceed pod_total_ind and must match exactly where oi2526==0."""
    npz_path = ROOT / "results/master_grid_2x2nm.npz"
    if not npz_path.exists():
        pytest.skip("Run mc_engine first")
    z = np.load(npz_path)
    p_ao = z["pod_atsb_oi18"].astype(np.float64)
    p_tot = z["pod_total_ind"].astype(np.float64)
    oi25 = z["oi2526_frac"].astype(np.float64)
    assert float(np.max(p_ao - p_tot)) <= 1e-6, "pod_atsb_oi18 exceeded pod_total_ind (Jensen bug!)"
    no_armada = oi25 == 0.0
    assert np.allclose(p_ao[no_armada], p_tot[no_armada], atol=1e-5), "Mismatch where oi2526_frac == 0"


def test_b3_honest_bathy_flag_and_r3_r8_monotonicity():
    """R1 Fix B3: Cells with has_bathy==False must have NaN depth/slope (no -4800m placeholder) and exact r3<=ind<=r8."""
    npz_path = ROOT / "results/master_grid_2x2nm.npz"
    if not npz_path.exists():
        pytest.skip("Run mc_engine first")
    z = np.load(npz_path)
    hb = z["has_bathy"].astype(bool)
    depth = z["mean_depth_m"].astype(np.float64)
    slope = z["max_slope_deg"].astype(np.float64)
    assert np.all(np.isnan(depth[~hb])), "Found non-NaN placeholder depth where has_bathy == False"
    assert np.all(np.isnan(slope[~hb])), "Found non-NaN placeholder slope where has_bathy == False"
    assert np.all(np.isfinite(depth[hb])), "Found NaN depth where has_bathy == True"
    r3 = z["pod_total_r3"].astype(np.float64)
    ind = z["pod_total_ind"].astype(np.float64)
    r8 = z["pod_total_r8"].astype(np.float64)
    assert float(np.max(r3 - ind)) <= 1e-6, "pod_total_r3 > pod_total_ind"
    assert float(np.max(ind - r8)) <= 1e-6, "pod_total_ind > pod_total_r8"
