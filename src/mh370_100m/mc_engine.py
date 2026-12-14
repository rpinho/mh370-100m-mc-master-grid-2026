"""100-Million-Sample Vectorized MH370 Monte Carlo Engine & Exact Negative-Evidence Conditioning."""
from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.special import gammaln

from .arc_grid import (
    BLOCK_CELLS,
    CELL_NM,
    D_EDGES,
    D_MIN_NM,
    ND,
    NS,
    S_EDGES,
    S_MIN_NM,
    CurvilinearSeventhArc,
    MasterSeabedGrid,
    build_master_seabed_grid,
    current_max_rss_mib,
    resolve_data_root,
)

PINPOINT_SRC = resolve_data_root() / "mh370_joint_target_pinpoint/src"
if str(PINPOINT_SRC) not in sys.path:
    sys.path.insert(0, str(PINPOINT_SRC))

from mh370_pinpoint.observables import ObservableParams, load_verified_observables  # noqa: E402

# Ulich & Bodin (2026) 18:55:37Z VIIRS DNB Constant-True-Track (TT=185.84 deg, M0.828, chi2_red=1.11)
# Verified independently in mh370_ulich_viirs_dnb_light: 7th-Arc impact 37.36S, 89.53E (37.1S-37.8S)
VIIRS_ARC7_LAT_MEAN = -37.36
VIIRS_ARC7_LAT_SIGMA = 0.35


def _log_student_t_f32(x: np.ndarray, mu: float, sigma: float, df: float = 3.0) -> np.ndarray:
    z = (x - np.float32(mu)) / np.float32(sigma)
    c = np.float32(
        gammaln(0.5 * (df + 1.0)) - gammaln(0.5 * df) - 0.5 * np.log(df * np.pi) - np.log(sigma)
    )
    return c - np.float32(0.5 * (df + 1.0)) * np.log1p((z * z) / np.float32(df))


def _log_gauss_f32(x: np.ndarray, mu: float, sigma: float) -> np.ndarray:
    z = (x - np.float32(mu)) / np.float32(sigma)
    c = np.float32(-np.log(sigma * np.sqrt(2.0 * np.pi)))
    return c - np.float32(0.5) * (z * z)


def condition_on_failed_searches(
    prior: np.ndarray, pod: np.ndarray
) -> Tuple[np.ndarray, float]:
    """Exact Stone (1975) / byrohan/earhart negative-evidence Bayesian update (zero back-division)."""
    p_norm = np.asarray(prior, dtype=np.float64)
    total = float(p_norm.sum())
    if total <= 0.0:
        raise ValueError("Prior sum must be positive")
    p_norm = p_norm / total
    pod_clipped = np.clip(np.asarray(pod, dtype=np.float64), 0.0, 1.0)
    p_det_total = float(np.sum(p_norm * pod_clipped))
    surv = p_norm * (1.0 - pod_clipped)
    denom = float(surv.sum())
    if denom <= 0.0:
        raise ValueError("All prior mass had POD=1.0; posterior undefined")
    post = surv / denom
    return post, p_det_total


def run_100m_mc_priors(
    arc: CurvilinearSeventhArc,
    obs: ObservableParams,
    viable_npz_path: Path,
    total_samples: int = 100_000_000,
    n_chunks: int = 20,
    fork_a_sample_frac: float = 0.75,
    seed: int = 20261214,
) -> Dict[str, np.ndarray]:
    """Run true 100M chunked vectorized Monte Carlo for Fork A & Fork B on the expanded 2x2 NM grid."""
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)

    vz = np.load(viable_npz_path, allow_pickle=True)
    mc_cls = vz["model_class"]
    m_b = (mc_cls == "class2a_full_glide") | (mc_cls == "class2b_rec_glide")
    fb_lat = vz["end_lat"][m_b].astype(np.float64)
    fb_lon = vz["end_lon"][m_b].astype(np.float64)
    fb_chi2 = vz["chi2_red"][m_b].astype(np.float64)
    fb_s, fb_d = arc.latlon_to_sd(fb_lat, fb_lon)
    fb_logw = -0.5 * 12.0 * (fb_chi2 - np.min(fb_chi2))
    fb_probs = np.exp(np.clip(fb_logw, -30.0, 0.0))
    fb_probs /= fb_probs.sum()
    fb_cdf = np.cumsum(fb_probs)
    fb_cdf[-1] = 1.0

    dense_lat_f32 = arc.dense_lat.astype(np.float32)
    dense_s_f32 = arc.dense_s_nm.astype(np.float32)
    dense_nn_f32 = arc.dense_nn.astype(np.float32)
    wa_lats_f32 = obs.wa_lats.astype(np.float32)
    wa_logbf_f32 = np.log(np.clip(obs.wa_bfs, 1e-6, None)).astype(np.float32)

    bto_w = np.array([m[0] for m in obs.bto_bfo_modes], dtype=np.float64)
    bto_w /= bto_w.sum()
    bto_mu = np.array([m[1] for m in obs.bto_bfo_modes], dtype=np.float32)
    bto_sd = np.array([m[2] for m in obs.bto_bfo_modes], dtype=np.float32)

    eof_w = np.array([m[0] for m in obs.eof_modes], dtype=np.float64)
    eof_w /= eof_w.sum()
    eof_mu = np.array([m[1] for m in obs.eof_modes], dtype=np.float32)
    eof_sd = np.array([m[2] for m in obs.eof_modes], dtype=np.float32)

    acc_names = [
        "forkA_robust",
        "forkB_robust",
        "forkA_gauss",
        "forkB_gauss",
        "forkA_viirs_soft",
        "forkB_viirs_soft",
        "forkA_viirs_full",
        "forkB_viirs_full",
        "forkA_no_wa",
        "forkB_no_wa",
        "forkA_no_windage",
        "forkB_no_windage",
        "forkA_no_barnacle",
        "forkB_no_barnacle",
    ]
    grids = {k: np.zeros(NS * ND, dtype=np.float64) for k in acc_names}

    # R1 Fix B1: Track exact likelihood-weighted in-grid vs out-of-grid mass for both forks
    weight_in = {"forkA": 0.0, "forkB": 0.0}
    weight_out = {"forkA": 0.0, "forkB": 0.0}

    chunk_total = total_samples // n_chunks
    n_a_chunk = int(round(chunk_total * fork_a_sample_frac))
    n_b_chunk = chunk_total - n_a_chunk
    actual_a = 0
    actual_b = 0

    inv_cell = np.float32(1.0 / CELL_NM)
    s_min_f32 = np.float32(S_MIN_NM)
    d_min_f32 = np.float32(D_MIN_NM)
    inv_60 = np.float32(1.0 / 60.0)

    def _accumulate(flat_idx: np.ndarray, valid: np.ndarray, prefix: str, lat_f32: np.ndarray) -> None:
        # Evaluate primary robust weight on ALL samples (valid & invalid) to audit exact out-of-grid mass
        ll_wa_all = np.interp(lat_f32, wa_lats_f32, wa_logbf_f32).astype(np.float32)
        ll_wind_t_all = _log_student_t_f32(lat_f32, obs.windage_mean_lat, obs.windage_sd_lat, df=3.0)
        ll_barn_t_all = _log_student_t_f32(lat_f32, obs.barnacle_mean_lat, obs.barnacle_sd_eff, df=3.0)
        ll_rob_all = ll_wa_all + ll_wind_t_all + ll_barn_t_all
        w_rob_all = np.exp(np.clip(ll_rob_all + np.float32(5.5), -35.0, 20.0)).astype(np.float64)

        w_valid = w_rob_all[valid]
        weight_in[prefix] += float(w_valid.sum())
        if not np.all(valid):
            weight_out[prefix] += float(w_rob_all[~valid].sum())

        idx = flat_idx[valid]
        lat_v = lat_f32[valid]
        ll_wa = ll_wa_all[valid]
        ll_wind_t = ll_wind_t_all[valid]
        ll_barn_t = ll_barn_t_all[valid]
        ll_rob = ll_rob_all[valid]

        ll_wind_g = _log_gauss_f32(lat_v, obs.windage_mean_lat, obs.windage_sd_lat)
        ll_barn_g = _log_gauss_f32(lat_v, obs.barnacle_mean_lat, obs.barnacle_sd_eff)
        ll_viirs_t = _log_student_t_f32(lat_v, VIIRS_ARC7_LAT_MEAN, VIIRS_ARC7_LAT_SIGMA, df=3.0)
        ll_gau = ll_wa + ll_wind_g + ll_barn_g

        w_gau = np.exp(np.clip(ll_gau + np.float32(5.5), -35.0, 20.0)).astype(np.float64)
        w_vs = np.exp(np.clip(ll_rob + np.float32(0.5) * ll_viirs_t + np.float32(6.5), -35.0, 20.0)).astype(np.float64)
        w_vf = np.exp(np.clip(ll_rob + ll_viirs_t + np.float32(7.5), -35.0, 20.0)).astype(np.float64)
        w_nowa = np.exp(np.clip(ll_wind_t + ll_barn_t + np.float32(5.0), -35.0, 20.0)).astype(np.float64)
        w_nowi = np.exp(np.clip(ll_wa + ll_barn_t + np.float32(3.5), -35.0, 20.0)).astype(np.float64)
        w_noba = np.exp(np.clip(ll_wa + ll_wind_t + np.float32(3.5), -35.0, 20.0)).astype(np.float64)

        grids[f"{prefix}_robust"] += np.bincount(idx, weights=w_valid, minlength=NS * ND)
        grids[f"{prefix}_gauss"] += np.bincount(idx, weights=w_gau, minlength=NS * ND)
        grids[f"{prefix}_viirs_soft"] += np.bincount(idx, weights=w_vs, minlength=NS * ND)
        grids[f"{prefix}_viirs_full"] += np.bincount(idx, weights=w_vf, minlength=NS * ND)
        grids[f"{prefix}_no_wa"] += np.bincount(idx, weights=w_nowa, minlength=NS * ND)
        grids[f"{prefix}_no_windage"] += np.bincount(idx, weights=w_nowi, minlength=NS * ND)
        grids[f"{prefix}_no_barnacle"] += np.bincount(idx, weights=w_noba, minlength=NS * ND)

    for _ in range(n_chunks):
        # --- Fork A: Unpiloted Spiral Dive / Ghost / RAT ---
        u_mode = rng.random(n_a_chunk, dtype=np.float32)
        mode_idx = np.where(u_mode < bto_w[0], 0, np.where(u_mode < bto_w[0] + bto_w[1], 1, 2))
        lat_a_arc = bto_mu[mode_idx] + rng.standard_normal(n_a_chunk, dtype=np.float32) * bto_sd[mode_idx]
        s_a = np.interp(lat_a_arc, dense_lat_f32, dense_s_f32).astype(np.float32)

        u_eof = rng.random(n_a_chunk, dtype=np.float32)
        eof_idx = np.where(u_eof < eof_w[0], 0, 1)
        d_a = eof_mu[eof_idx] + rng.standard_normal(n_a_chunk, dtype=np.float32) * eof_sd[eof_idx]
        # Exact impact latitude at (s_a, d_a)
        nn_a = np.interp(s_a, dense_s_f32, dense_nn_f32).astype(np.float32)
        lat_a = lat_a_arc + (d_a * nn_a) * inv_60

        si_a = np.floor((s_a - s_min_f32) * inv_cell).astype(np.int32)
        di_a = np.floor((d_a - d_min_f32) * inv_cell).astype(np.int32)
        valid_a = (si_a >= 0) & (si_a < NS) & (di_a >= 0) & (di_a < ND)
        flat_a = si_a * ND + di_a
        _accumulate(flat_a, valid_a, "forkA", lat_a)
        actual_a += n_a_chunk

        # --- Fork B: Piloted Controlled Glide ---
        u_fb = rng.random(n_b_chunk, dtype=np.float64)
        fb_pick = np.searchsorted(fb_cdf, u_fb, side="right")
        fb_pick = np.minimum(fb_pick, len(fb_s) - 1)
        s_b = fb_s[fb_pick].astype(np.float32) + rng.standard_normal(n_b_chunk, dtype=np.float32) * np.float32(3.0)
        d_b = fb_d[fb_pick].astype(np.float32) + rng.standard_normal(n_b_chunk, dtype=np.float32) * np.float32(3.0)
        # R1 Minor Fix 2: Evaluate drift likelihoods at exact impact latitude (s_b, d_b), not arc-projected (s_b, 0)!
        lat_b_arc = np.interp(s_b, dense_s_f32, dense_lat_f32).astype(np.float32)
        nn_b = np.interp(s_b, dense_s_f32, dense_nn_f32).astype(np.float32)
        lat_b = lat_b_arc + (d_b * nn_b) * inv_60

        si_b = np.floor((s_b - s_min_f32) * inv_cell).astype(np.int32)
        di_b = np.floor((d_b - d_min_f32) * inv_cell).astype(np.int32)
        valid_b = (si_b >= 0) & (si_b < NS) & (di_b >= 0) & (di_b < ND)
        flat_b = si_b * ND + di_b
        _accumulate(flat_b, valid_b, "forkB", lat_b)
        actual_b += n_b_chunk

    elapsed = time.perf_counter() - t0
    out: Dict[str, np.ndarray] = {}
    for k, arr in grids.items():
        g2d = arr.reshape(NS, ND)
        s_sum = float(g2d.sum())
        out[k] = (g2d / s_sum) if s_sum > 0.0 else g2d

    drop_a = weight_out["forkA"] / max(weight_in["forkA"] + weight_out["forkA"], 1e-30)
    drop_b = weight_out["forkB"] / max(weight_in["forkB"] + weight_out["forkB"], 1e-30)
    out["_meta_elapsed_s"] = np.array([elapsed], dtype=np.float64)
    out["_meta_samples"] = np.array([actual_a, actual_b, actual_a + actual_b], dtype=np.int64)
    out["_meta_dropped_frac"] = np.array([drop_a, drop_b], dtype=np.float64)
    return out


def aggregate_to_10x10_blocks(arr_2x2: np.ndarray, agg: str = "sum") -> np.ndarray:
    """Aggregate (NS=430, ND=110) 2x2 NM grid into exact (86, 22) 10x10 NM blocks."""
    ns_b = NS // BLOCK_CELLS
    nd_b = ND // BLOCK_CELLS
    reshaped = arr_2x2.reshape(ns_b, BLOCK_CELLS, nd_b, BLOCK_CELLS)
    if agg == "sum":
        return reshaped.sum(axis=(1, 3))
    if agg == "mean":
        return reshaped.mean(axis=(1, 3))
    if agg == "max":
        return reshaped.max(axis=(1, 3))
    if agg == "nanmean":
        with np.errstate(all="ignore"):
            return np.nanmean(reshaped, axis=(1, 3))
    if agg == "nanmax":
        with np.errstate(all="ignore"):
            return np.nanmax(reshaped, axis=(1, 3))
    raise ValueError(f"Unknown agg={agg}")


def run_unified_hypothesis_ledger(
    p_det_fork_a: float,
    p_det_fork_b: float,
    p_det_viirs: float,
    n_draws: int = 200_000,
    seed: int = 20261214,
) -> Dict[str, object]:
    """MH370 unified Bayes-factor ledger (relabeling-invariant uniform probs + log-uniform BFs)."""
    rng = np.random.default_rng(seed)
    u = lambda lo, hi: rng.uniform(lo, hi, n_draws)
    lu = lambda lo, hi: np.exp(rng.uniform(np.log(lo), np.log(hi), n_draws))

    p_piloted = u(0.15, 0.40)
    p_unpiloted = 1.0 - p_piloted

    surv_a = np.clip(1.0 - rng.normal(p_det_fork_a, 0.03, n_draws), 0.02, 0.99)
    surv_b = np.clip(1.0 - rng.normal(p_det_fork_b, 0.02, n_draws), 0.05, 0.99)
    surv_v = np.clip(1.0 - rng.normal(p_det_viirs, 0.03, n_draws), 0.02, 0.99)

    bf_b_phys = lu(0.35, 1.20)
    bf_viirs_lee = lu(0.08, 0.35)
    bf_viirs_wa = lu(0.15, 0.45)
    bf_h4 = lu(1e-6, 1e-4)

    w_a = p_unpiloted * surv_a
    w_b = p_piloted * bf_b_phys * surv_b
    w_v = (0.15 * p_unpiloted) * bf_viirs_lee * bf_viirs_wa * surv_v
    w_4 = 0.05 * bf_h4

    tot = w_a + w_b + w_v + w_4
    shares = {
        "H1_ForkA_Unpiloted_SpiralDive": w_a / tot,
        "H2_ForkB_Piloted_ControlledGlide": w_b / tot,
        "H3_UlichBodin_VIIRS_37.36S": w_v / tot,
        "H4_WSPR_Northern_NullFalsified": w_4 / tot,
    }
    return {
        "n_draws": n_draws,
        "bug_fix_note": "Uniform draws on bounded [0,1] probabilities (relabeling-invariant); Log-Uniform strictly on positive Bayes factors.",
        "posterior_quantiles_5_25_50_75_95": {
            k: [round(float(x), 4) for x in np.percentile(v, [5, 25, 50, 75, 95])]
            for k, v in shares.items()
        },
        "median_shares_pct": {k: round(100.0 * float(np.median(v)), 2) for k, v in shares.items()},
    }


def run_synthetic_controls(grid: MasterSeabedGrid, seed: int = 20261214) -> Dict[str, object]:
    """Verify exact negative-evidence math, zero-POD leakage, and planted-wreck Top-10 recovery."""
    rng = np.random.default_rng(seed)

    syn_prior = rng.uniform(0.1, 1.0, size=(NS, ND))
    syn_prior /= syn_prior.sum()
    post_ind, pdet_syn = condition_on_failed_searches(syn_prior, grid.pod_total_ind)
    exact_pdet = float(np.sum(syn_prior * grid.pod_total_ind))
    c1_err = abs(pdet_syn - exact_pdet)
    c1_sum_err = abs(float(post_ind.sum()) - 1.0)

    full_mask = np.zeros((NS, ND), dtype=np.float64)
    full_mask[:100, :40] = 1.0
    post_zero, _ = condition_on_failed_searches(syn_prior, full_mask)
    c2_leak = float(post_zero[:100, :40].max())

    steep_mask = grid.has_bathy & (np.nan_to_num(grid.max_slope_deg, nan=0.0) >= 15.0) & (grid.oi2526_frac < 0.05)
    steep_coords = np.argwhere(steep_mask)
    n_trials = 200
    hits_top10 = 0
    SS, DD = np.meshgrid(grid.s_centers, grid.d_centers, indexing="ij")
    for _ in range(n_trials):
        si, di = steep_coords[rng.integers(0, len(steep_coords))]
        s0 = grid.s_centers[si] + rng.normal(0.0, 4.0)
        d0 = grid.d_centers[di] + rng.normal(0.0, 4.0)
        pr = np.exp(-0.5 * (((SS - s0) / 10.0) ** 2 + ((DD - d0) / 10.0) ** 2))
        po, _ = condition_on_failed_searches(pr, grid.pod_total_ind)
        blk = aggregate_to_10x10_blocks(po, "sum")
        top10 = np.argsort(blk.ravel())[::-1][:10]
        true_blk = (si // BLOCK_CELLS) * (ND // BLOCK_CELLS) + (di // BLOCK_CELLS)
        if true_blk in top10:
            hits_top10 += 1

    return {
        "control1_pdet_abs_err": c1_err,
        "control1_post_sum_err": c1_sum_err,
        "control2_pod1_max_leakage": c2_leak,
        "control3_steep_wreck_top10_recovery_rate": hits_top10 / n_trials,
        "control3_trials": n_trials,
        "all_passed": (c1_err < 1e-12) and (c1_sum_err < 1e-12) and (c2_leak == 0.0) and (hits_top10 / n_trials >= 0.90),
    }


def run_full_pipeline(
    out_dir: Path,
    total_samples: int = 100_000_000,
    n_chunks: int = 20,
) -> Dict[str, object]:
    """Execute full 100M MH370 master grid, P_det_total audit, 18-variant consensus, and save outputs."""
    data_root = resolve_data_root()
    data_raw_dir = data_root / "mh370_joint_target_pinpoint/data/raw"
    viable_npz = data_root / "mh370_piloted_maneuver_escape/results/viable_endpoints.npz"
    doc_kml = data_raw_dir / "armada/doc.kml"

    arc = CurvilinearSeventhArc(doc_kml)
    obs = load_verified_observables(data_raw_dir / "observables")

    print("[1/5] Streaming 4-layer 5m AusSeabed mosaic + GMRT + OI 2018 + OI 2025-26 onto expanded 2x2 NM master grid...", flush=True)
    grid = build_master_seabed_grid(data_raw_dir, arc)

    print("[2/5] Running pre-unblinding synthetic negative-evidence & hidden-wreck controls...", flush=True)
    controls = run_synthetic_controls(grid)
    assert controls["all_passed"], f"Synthetic controls failed: {controls}"

    print(f"[3/5] Running {total_samples:,}-sample vectorized MH370 Monte Carlo ({n_chunks} chunks)...", flush=True)
    priors = run_100m_mc_priors(arc, obs, viable_npz, total_samples=total_samples, n_chunks=n_chunks)
    mc_elapsed = float(priors["_meta_elapsed_s"][0])
    n_a, n_b, n_tot = [int(x) for x in priors["_meta_samples"]]
    drop_a, drop_b = [float(x) for x in priors["_meta_dropped_frac"]]

    def _mix(w_a: float, key_a: str, key_b: str) -> np.ndarray:
        m = w_a * priors[key_a] + (1.0 - w_a) * priors[key_b]
        return m / m.sum()

    prior_base = _mix(0.75, "forkA_robust", "forkB_robust")
    prior_a_only = priors["forkA_robust"]
    prior_b_only = priors["forkB_robust"]
    prior_viirs_soft = _mix(0.75, "forkA_viirs_soft", "forkB_viirs_soft")
    prior_viirs_full = _mix(0.75, "forkA_viirs_full", "forkB_viirs_full")

    # R1 Fix B2: Exact pixel-level pod_atsb_oi18 (never cell-averaged 1-(1-pA)*(1-pB)!)
    pod_atsb = grid.pod_atsb
    pod_atsb_oi18 = grid.pod_atsb_oi18
    pod_all_ind = grid.pod_total_ind

    post_base, pdet_base = condition_on_failed_searches(prior_base, pod_all_ind)
    post_a_only, pdet_a_only = condition_on_failed_searches(prior_a_only, pod_all_ind)
    post_b_only, pdet_b_only = condition_on_failed_searches(prior_b_only, pod_all_ind)
    post_viirs_soft, pdet_viirs_soft = condition_on_failed_searches(prior_viirs_soft, pod_all_ind)
    post_viirs_full, pdet_viirs_full = condition_on_failed_searches(prior_viirs_full, pod_all_ind)

    pdet_summary = {
        "baseline_ForkAB_75_25_VIIRS_OFF": {
            "P_det_ATSB_only": round(float(np.sum(prior_base * pod_atsb)), 4),
            "P_det_ATSB_plus_OI2018": round(float(np.sum(prior_base * pod_atsb_oi18)), 4),
            "P_det_ALL_terrain_degraded": round(pdet_base, 4),
            "P_det_ALL_flat_POD_naive": round(float(np.sum(prior_base * grid.pod_total_flat)), 4),
            "P_det_ALL_correlated_POD": round(float(np.sum(prior_base * grid.pod_total_corr)), 4),
            "P_det_ALL_steep10_POD": round(float(np.sum(prior_base * grid.pod_total_steep10)), 4),
            "P_still_unfound_after_all_searches": round(1.0 - pdet_base, 4),
        },
        "ForkA_Unpiloted_Only": {
            "P_det_ATSB_only": round(float(np.sum(prior_a_only * pod_atsb)), 4),
            "P_det_ATSB_plus_OI2018": round(float(np.sum(prior_a_only * pod_atsb_oi18)), 4),
            "P_det_ALL_terrain_degraded": round(pdet_a_only, 4),
            "P_det_ALL_flat_POD_naive": round(float(np.sum(prior_a_only * grid.pod_total_flat)), 4),
        },
        "ForkB_ControlledGlide_Only": {
            "P_det_ATSB_only": round(float(np.sum(prior_b_only * pod_atsb)), 4),
            "P_det_ATSB_plus_OI2018": round(float(np.sum(prior_b_only * pod_atsb_oi18)), 4),
            "P_det_ALL_terrain_degraded": round(pdet_b_only, 4),
            "P_det_ALL_flat_POD_naive": round(float(np.sum(prior_b_only * grid.pod_total_flat)), 4),
        },
        "UlichBodin_VIIRS_ON_Soft_w0.5": {
            "P_det_ALL_terrain_degraded": round(pdet_viirs_soft, 4),
        },
        "UlichBodin_VIIRS_ON_Full_w1.0": {
            "P_det_ALL_terrain_degraded": round(pdet_viirs_full, 4),
        },
    }

    print("[4/5] Computing 18-variant consensus ranking over 10 x 10 NM priority squares...", flush=True)
    variants: Dict[str, Tuple[np.ndarray, np.ndarray]] = {
        "01_baseline_75A_25B_t3_indPOD": (prior_base, pod_all_ind),
        "02_fork_50A_50B": (_mix(0.50, "forkA_robust", "forkB_robust"), pod_all_ind),
        "03_fork_90A_10B": (_mix(0.90, "forkA_robust", "forkB_robust"), pod_all_ind),
        "04_fork_100A_0B": (prior_a_only, pod_all_ind),
        "05_fork_0A_100B": (prior_b_only, pod_all_ind),
        "06_gaussian_lik": (_mix(0.75, "forkA_gauss", "forkB_gauss"), pod_all_ind),
        "07_pod_correlated": (prior_base, grid.pod_total_corr),
        "08_pod_flat_naive": (prior_base, grid.pod_total_flat),
        "09_pod_steep10": (prior_base, grid.pod_total_steep10),
        "10_armada_swath_3km": (prior_base, grid.pod_total_r3),
        "11_armada_swath_8km": (prior_base, grid.pod_total_r8),
        "12_loo_no_wa_beach": (_mix(0.75, "forkA_no_wa", "forkB_no_wa"), pod_all_ind),
        "13_loo_no_windage": (_mix(0.75, "forkA_no_windage", "forkB_no_windage"), pod_all_ind),
        "14_loo_no_barnacle": (_mix(0.75, "forkA_no_barnacle", "forkB_no_barnacle"), pod_all_ind),
        "15_viirs_ulich_soft_w0.5": (prior_viirs_soft, pod_all_ind),
        "16_viirs_ulich_full_w1.0": (prior_viirs_full, pod_all_ind),
        "17_viirs_soft_forkA_only": (priors["forkA_viirs_soft"], pod_all_ind),
        "18_viirs_full_forkA_only": (priors["forkA_viirs_full"], pod_all_ind),
    }

    ns_b = NS // BLOCK_CELLS
    nd_b = ND // BLOCK_CELLS
    n_blocks = ns_b * nd_b

    block_shares_all = np.zeros((len(variants), n_blocks), dtype=np.float64)
    in_top20_votes = np.zeros(n_blocks, dtype=np.int32)
    variant_pdets = {}
    for vi, (vname, (vprior, vpod)) in enumerate(variants.items()):
        vpost, vpdet = condition_on_failed_searches(vprior, vpod)
        variant_pdets[vname] = round(vpdet, 4)
        b_share = aggregate_to_10x10_blocks(vpost, "sum").ravel()
        block_shares_all[vi] = b_share
        top20 = np.argsort(b_share)[::-1][:20]
        in_top20_votes[top20] += 1

    # Scenario-specific survival decompositions (R1 Minor Fix 1!)
    surv_a_base = 0.75 * prior_a_only * (1.0 - pod_all_ind)
    surv_b_base = 0.25 * prior_b_only * (1.0 - pod_all_ind)
    blk_fork_a_base = (
        aggregate_to_10x10_blocks(surv_a_base, "sum").ravel()
        / np.clip(aggregate_to_10x10_blocks(surv_a_base + surv_b_base, "sum").ravel(), 1e-18, None)
    )

    surv_a_viirs = 0.75 * priors["forkA_viirs_full"] * (1.0 - pod_all_ind)
    surv_b_viirs = 0.25 * priors["forkB_viirs_full"] * (1.0 - pod_all_ind)
    blk_fork_a_viirs = (
        aggregate_to_10x10_blocks(surv_a_viirs, "sum").ravel()
        / np.clip(aggregate_to_10x10_blocks(surv_a_viirs + surv_b_viirs, "sum").ravel(), 1e-18, None)
    )

    blk_post_base = aggregate_to_10x10_blocks(post_base, "sum").ravel()
    blk_post_viirs = aggregate_to_10x10_blocks(post_viirs_full, "sum").ravel()
    blk_has_bathy_pct = 100.0 * aggregate_to_10x10_blocks(grid.has_bathy.astype(np.float64), "mean").ravel()
    blk_depth = aggregate_to_10x10_blocks(grid.mean_depth_m, "nanmean").ravel()
    blk_max_slope = aggregate_to_10x10_blocks(grid.max_slope_deg, "nanmax").ravel()
    blk_mean_slope = aggregate_to_10x10_blocks(grid.mean_slope_deg, "nanmean").ravel()
    blk_pod_total = aggregate_to_10x10_blocks(pod_all_ind, "mean").ravel()
    blk_mos = aggregate_to_10x10_blocks(grid.mosaic_frac, "mean").ravel()
    blk_oi18 = aggregate_to_10x10_blocks(grid.oi18_frac, "mean").ravel()
    blk_oi25 = aggregate_to_10x10_blocks(grid.oi2526_frac, "mean").ravel()
    blk_med_share = np.median(block_shares_all, axis=0)

    order_base = np.argsort(blk_post_base)[::-1]
    order_viirs = np.argsort(blk_post_viirs)[::-1]

    def _opt_round(val: float, digits: int) -> Optional[float]:
        return None if not np.isfinite(val) else round(float(val), digits)

    def _build_top_rows(
        order_idx: np.ndarray, share_vec: np.ndarray, fork_a_vec: np.ndarray, n_top: int = 20
    ) -> List[Dict[str, object]]:
        rows = []
        for rank, bidx in enumerate(order_idx[:n_top], 1):
            bi = int(bidx // nd_b)
            bj = int(bidx % nd_b)
            s_ctr = S_MIN_NM + (bi + 0.5) * (BLOCK_CELLS * CELL_NM)
            d_ctr = D_MIN_NM + (bj + 0.5) * (BLOCK_CELLS * CELL_NM)
            lat_c, lon_c = arc.sd_to_latlon(np.array([s_ctr]), np.array([d_ctr]))
            fa_pct = 100.0 * float(fork_a_vec[bidx])
            fb_pct = 100.0 - fa_pct
            fork_tag = "A" if fa_pct >= 50.0 else "B"
            hb_pct = round(float(blk_has_bathy_pct[bidx]), 1)
            rows.append({
                "rank": rank,
                "square_id": f"SQ{rank:02d}_{fork_tag}_{abs(float(lat_c[0])):.1f}S",
                "block_si": bi,
                "block_di": bj,
                "s_along_nm": round(float(s_ctr), 1),
                "d_cross_nm": round(float(d_ctr), 1),
                "center_lat": round(float(lat_c[0]), 4),
                "center_lon": round(float(lon_c[0]), 4),
                "post_prob_pct": round(100.0 * float(share_vec[bidx]), 3),
                "median_18var_pct": round(100.0 * float(blk_med_share[bidx]), 3),
                "consensus_votes_18": int(in_top20_votes[bidx]),
                "fork_a_share_pct": round(fa_pct, 1),
                "fork_b_share_pct": round(fb_pct, 1),
                "has_bathy_pct": hb_pct,
                "mean_depth_m": _opt_round(blk_depth[bidx], 0),
                "max_slope_deg": _opt_round(blk_max_slope[bidx], 1),
                "mean_slope_deg": _opt_round(blk_mean_slope[bidx], 1),
                "prior_sonar_pod_pct": round(100.0 * float(blk_pod_total[bidx]), 1),
                "atsb_5m_pct": round(100.0 * float(blk_mos[bidx]), 1),
                "oi2018_pct": round(100.0 * float(blk_oi18[bidx]), 1),
                "oi2526_pct": round(100.0 * float(blk_oi25[bidx]), 1),
            })
        return rows

    top20_base = _build_top_rows(order_base, blk_post_base, blk_fork_a_base, n_top=20)
    top10_viirs = _build_top_rows(order_viirs, blk_post_viirs, blk_fork_a_viirs, n_top=10)

    post_fork_a_total = float(surv_a_base.sum() / (surv_a_base.sum() + surv_b_base.sum()))
    post_fork_b_total = 1.0 - post_fork_a_total

    ledger = run_unified_hypothesis_ledger(
        p_det_fork_a=pdet_a_only,
        p_det_fork_b=pdet_b_only,
        p_det_viirs=pdet_viirs_full,
    )

    print("[5/5] Saving master grid NPZ, CSVs, and JSON summary...", flush=True)
    res_dir = out_dir / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    summary = {
        "social_embargo": "SOCIAL EMBARGO: no X/social until Ricardo's green light.",
        "mc_total_samples": n_tot,
        "mc_fork_a_samples": n_a,
        "mc_fork_b_samples": n_b,
        "dropped_fork_a_weight_frac": round(drop_a, 6),
        "dropped_fork_b_weight_frac": round(drop_b, 6),
        "mc_elapsed_sec": round(mc_elapsed, 2),
        "peak_rss_mib": round(current_max_rss_mib(), 1),
        "grid_shape_2x2nm": [NS, ND],
        "block_shape_10x10nm": [ns_b, nd_b],
        "synthetic_controls": controls,
        "p_det_total_summary": pdet_summary,
        "variant_p_det_totals": variant_pdets,
        "post_search_fork_split_baseline": {
            "pre_search_fork_a_pct": 75.0,
            "pre_search_fork_b_pct": 25.0,
            "post_search_fork_a_pct": round(100.0 * post_fork_a_total, 2),
            "post_search_fork_b_pct": round(100.0 * post_fork_b_total, 2),
        },
        "top10_cumulative_post_pct_baseline": round(sum(r["post_prob_pct"] for r in top20_base[:10]), 2),
        "top20_cumulative_post_pct_baseline": round(sum(r["post_prob_pct"] for r in top20_base[:20]), 2),
        "top10_cumulative_post_pct_viirs_full": round(sum(r["post_prob_pct"] for r in top10_viirs[:10]), 2),
        "top10_priority_squares_baseline": top20_base[:10],
        "top20_priority_squares_baseline": top20_base,
        "top10_priority_squares_viirs_full": top10_viirs,
        "unified_hypothesis_ledger": ledger,
    }

    with open(res_dir / "master_grid_results.json", "w") as f:
        json.dump(summary, f, indent=2)

    def _csv_rows(rows: List[Dict[str, object]]) -> List[Dict[str, object]]:
        out_r = []
        for r in rows:
            c = dict(r)
            for k in ("mean_depth_m", "max_slope_deg", "mean_slope_deg"):
                if c[k] is None:
                    c[k] = "N/A"
            out_r.append(c)
        return out_r

    with open(res_dir / "top10_priority_squares.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(top20_base[0].keys()))
        w.writeheader()
        w.writerows(_csv_rows(top20_base[:10]))

    with open(res_dir / "top10_priority_squares_viirs_on.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(top10_viirs[0].keys()))
        w.writeheader()
        w.writerows(_csv_rows(top10_viirs))

    np.savez_compressed(
        res_dir / "master_grid_2x2nm.npz",
        s_edges=S_EDGES,
        d_edges=D_EDGES,
        lat_grid=grid.lat_grid.astype(np.float32),
        lon_grid=grid.lon_grid.astype(np.float32),
        prior_base=prior_base.astype(np.float32),
        post_base=post_base.astype(np.float32),
        post_viirs_full=post_viirs_full.astype(np.float32),
        pod_atsb=pod_atsb.astype(np.float32),
        pod_oi18=grid.pod_oi18.astype(np.float32),
        pod_oi2526=grid.pod_oi2526.astype(np.float32),
        pod_atsb_oi18=pod_atsb_oi18.astype(np.float32),
        pod_total_ind=pod_all_ind.astype(np.float32),
        pod_total_r3=grid.pod_total_r3.astype(np.float32),
        pod_total_r8=grid.pod_total_r8.astype(np.float32),
        mosaic_frac=grid.mosaic_frac.astype(np.float32),
        oi18_frac=grid.oi18_frac.astype(np.float32),
        oi2526_frac=grid.oi2526_frac.astype(np.float32),
        has_bathy=grid.has_bathy.astype(np.bool_),
        max_slope_deg=grid.max_slope_deg.astype(np.float32),
        mean_depth_m=grid.mean_depth_m.astype(np.float32),
    )

    print(f"DONE in {mc_elapsed:.2f}s (MC) | Peak RSS: {current_max_rss_mib():.1f} MiB", flush=True)
    print(f"Dropped out-of-grid mass: Fork A = {100*drop_a:.4f}%, Fork B = {100*drop_b:.4f}%", flush=True)
    print(f"Cumulative P_det_total (Baseline Fork A+B, VIIRS OFF): {100*pdet_base:.2f}% (Fork A: {100*pdet_a_only:.2f}%, Fork B: {100*pdet_b_only:.2f}%)", flush=True)
    print(f"Cumulative P_det_total (Ulich/Bodin VIIRS ON Full):   {100*pdet_viirs_full:.2f}%", flush=True)
    return summary


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    run_full_pipeline(root)
