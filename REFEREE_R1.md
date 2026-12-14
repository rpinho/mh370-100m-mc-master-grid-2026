# REFEREE_R1.md — Clean-Room Audit of `mh370_100m_mc_master_grid`

- **Audit Date (UTC):** 2026-12-14
- **Referee Mode:** Blind `CLEAN_ROOM` (independent isolated compute environment)
- **Social Embargo:** Honored (`SOCIAL EMBARGO: no X/social until Ricardo's green light.`)
- **VERDICT:** **`VERDICT: REVISE`**

---

## 1. Independent Verification Summary (What Passed)

1. **Exact `100,000,000` (`1e8`) Vectorized MC Fresh-Directory Rerun on M4:**
   - Copied `src/`, `tests/`, and `pyproject.toml` into a clean temporary directory and executed `PYTHONPATH=src python -m mh370_100m.mc_engine`.
   - Completed `100,000,000` samples (`75,000,000` Fork A + `25,000,000` Fork B in `20 × 5M` chunks) in **`58.89 s`** (`991.9 MiB` peak RSS; claimed `58.25 s`, `976.8 MiB`).
   - Output diff against saved `results/master_grid_results.json` (excluding `mc_elapsed_sec` and `peak_rss_mib`), `results/top10_priority_squares.csv`, and `results/top10_priority_squares_viirs_on.csv`: **0 differences (bit-for-bit identical)**.
   - SHA-256 checksums of `src/mh370_100m/*.py` and `results/master_grid_results.json` match identically across independent environments.
2. **Test Suite (`pytest`):**
   - `5/5` tests PASSED in `1.14 s` (lane dir) and `1.02 s` (fresh rerun).
3. **Synthetic Controls:**
   - `control1_pdet_abs_err = 0.0`, `control1_post_sum_err = 1.1102e-16`, `control2_pod1_max_leakage = 0.0`, `control3_steep_wreck_top10_recovery_rate = 0.975` (`195/200` trials).
4. **Current-Code Headline Numbers & Arithmetic:**
   - Reproduced exact reported numbers: `P_det_total = 77.16%` (`ATSB 54.41%`, `ATSB+OI18 76.47%`; `Fork A 88.93%` vs `Fork B 41.88%`), negative-evidence flip `75/25 → 36.37% Fork A / 63.63% Fork B` (exact check `0.75*(1-0.8893)/(0.75*(1-0.8893)+0.25*(1-0.4188)) = 36.36% / 63.64%` within rounding).
   - Reproduced `VIIRS ON` (`w=1.0`): `P_det_total = 72.60%`, `SQ01_A_37.6S` at `(-37.5783°, 89.1878°)`, `d = +5.0 NM`, `max_slope_deg = 32.2°`, `mean_depth_m = -3654 m`, `prior_sonar_pod_pct = 83.0%` (ATSB only), `post_prob_pct = 3.091%`.
   - Verified log-weight clipping bounds `[-35.0, +20.0]` (`src/mh370_100m/mc_engine.py:158-164`) do **not** saturate across `lat ∈ [-40°, -25°]` (actual range `[-12.34, +0.94]`).

---

## 2. Blocking Bugs & Scientific Flaws (Required for `REVISE`)

### B1 (CRITICAL): Silent `22.48%` Fork B Domain Truncation & Renormalization Bias
- **Citations:** `src/mh370_100m/arc_grid.py:49-50`, `src/mh370_100m/mc_engine.py:200-204`, `src/mh370_100m/mc_engine.py:211-212`
- **Finding:** The master grid spans `S_MIN_NM, S_MAX_NM = -320.0, 260.0` and `D_MIN_NM, D_MAX_NM = -40.0, 130.0`. However, the `5,729` Fork B controlled-glide endpoints loaded from `viable_endpoints.npz` span `s ∈ [-116.91, +481.07] NM` (`lat ∈ [-36.499°, -29.968°]`) and `d ∈ [-67.79, +119.47] NM`.
- **Exact M4 Diagnostic:**
  - Unweighted Fork B endpoints outside grid: **`21.56%`** (`19.74%` with `s >= 260 NM`, `1.89%` with `d < -40 NM`).
  - `chi2`-weighted Fork B mass outside grid: **`19.82%`** (`18.23%` with `s >= 260 NM`, `1.68%` with `d < -40 NM`).
  - **Full-likelihood-weighted (WA + windage + barnacle) Fork B mass outside grid: `22.48%`** (`20.74%` with `s >= 260 NM`, `1.86%` with `d < -40 NM`).
  - (Fork A also drops `3.52%` unweighted samples south of `S_MIN_NM = -320 NM`.)
- **Impact on Headline Results:**
  1. `mc_engine.py:202` silently drops out-of-grid samples and `mc_engine.py:212` renormalizes the truncated grid to `1.0`. Because all dropped Fork B mass (`s >= 260 NM` or `d < -40 NM`) lies in unsearched ocean (`POD = 0.0`), this **biases `P_det_ForkB` upward by ~`+9.4 pp`** (`41.88%` reported vs `~32.5%` untruncated) and **biases headline `P_det_total` upward by ~`+2.35 pp`** (`77.16%` reported vs `~74.8%` untruncated), while understating the post-search Fork B posterior share (`63.63%` vs `~67.0%`).
  2. **4 of the Top 10 baseline priority squares** are jammed directly against the artificial grid boundary: `SQ01_B_32.6S` (`block_si = 57`, max block), `SQ02_B_31.7S` (`block_di = 0`, min block), `SQ03_B_32.5S` (`block_si = 57`), and `SQ05_B_31.6S` (`block_si = 57, block_di = 0`). The true Fork B posterior mode extends north of `s = 260 NM` and NW of `d = -40 NM`.
- **Required Fix:** Expand the curvilinear master grid to encompass the full physical Fork B support (e.g., `S_MIN_NM, S_MAX_NM = -350.0, 500.0`, `D_MIN_NM, D_MAX_NM = -80.0, 130.0`), explicitly log out-of-grid mass for both forks, and add a permanent pytest assertion that out-of-grid likelihood-weighted mass is `< 0.5%`.

### B2 (MAJOR): Spatial-Aggregation Error in `P_det_ATSB_plus_OI2018` (`+0.61 pp` Bias)
- **Citations:** `src/mh370_100m/mc_engine.py:358` vs `src/mh370_100m/arc_grid.py:266,288,322`; `RESULTS.md:22-23`
- **Finding:** `pod_total_ind` is properly averaged at pixel level (`1 - mean((1 - p_atsb)(1 - p_oi18)(1 - p_oi25))`), but `mc_engine.py:358` computes `pod_atsb_oi18 = 1.0 - (1.0 - grid.pod_atsb) * (1.0 - grid.pod_oi18)` from `2 × 2 NM` cell averages. Because `E[(1-X)(1-Y)] != (1-E[X])(1-E[Y])` when ATSB and OI 2018 footprints are spatially correlated/disjoint within boundary cells, this introduces a systematic bias.
- **Exact M4 Diagnostic:** Restricted strictly to cells with `oi2526_frac == 0` (where exact pixel-level ATSB+OI18 equals `pod_total_ind`), `max |pod_cell_avg - pod_exact| = 0.1271`, `486` cells err by `> 0.01`, and the prior-weighted upward bias is **`+0.6063 pp` (`+0.0061`)**. Thus `P_det_ATSB_plus_OI2018 = 76.47%` is overstated by at least `0.61 pp`, which makes the apparent incremental gain of OI 2025–26 Armada look ~2× smaller than it is (`0.69 pp` reported vs `~1.30 pp` true).
- **Required Fix:** Accumulate `sum_s_atsb_oi18` at pixel level in `arc_grid.py:266-293`, expose `pod_atsb_oi18` on `MasterSeabedGrid`, and add a pytest check that `pod_atsb_oi18 <= pod_total_ind + 1e-12` everywhere (and equals `pod_total_ind` where `oi2526_frac == 0`).

### B3 (MAJOR): Adversarial Check on `-4800 m / 3.0°` Defaults & Inaccurate Disclosure
- **Citations:** `src/mh370_100m/arc_grid.py:37-45,310-312,326-327`, `RESULTS.md:44-55`, `GRIEF.md:6`
- **Finding:**
  1. **Confirmed fallback:** `15,047 / 24,650` (`61.04%`) of master grid cells—and **100% (`25/25` cells) of every Top 10 baseline square `SQ01–SQ10`**—have `has_bathy == False` and receive hardcoded placeholder defaults `mean_depth_m = -4800.0`, `max_slope_deg = 3.0`, `mean_slope_deg = 3.0` (`arc_grid.py:310-312`).
  2. **Inaccurate disclosure in `GRIEF.md:6`:** `GRIEF.md:6` attributes this to being *"outside `±40 NM` (`+55` to `+65 NM` SE and `-35 NM` NW)"*. However, `SQ02_B_31.7S` (`lat ∈ [-31.77°, -31.59°]`, `d = -35.0 NM`) and `SQ05_B_31.6S` (`lat ∈ [-31.65°, -31.46°]`, `d = -35.0 NM`) are **inside `±40 NM`**; they lack GMRT/ATSB GeoTIFF pixels because `BANDS` (`arc_grid.py:37-45`) stops at `-32.0°S`.
  3. **Missing table disclosure in `RESULTS.md:44-55`:** The headline Top-10 table reports `-4800` and `3.0°` as numeric bathymetry/slope values with no `has_bathy` flag or footnote marking them as nominal defaults.
  4. **Armada `3 km` / `8 km` fallback bug (`arc_grid.py:326-327`):** When `has_b == False`, `pod_total_r3` and `pod_total_r8` fall back to `pod_total_ind` (`5.5 km` swath) instead of querying `radius_km = 3.0` / `8.0` at cell centers.
- **Required Fix:** Correct `GRIEF.md:6` to distinguish `|d| > 40 NM` vs `lat > -32.0°S`, add a `has_bathy` column/footnote in `RESULTS.md` and CSVs (or pull GEBCO/GMRT north of `-32°S` and beyond `+40 NM`), and fix `arc_grid.py:326-327` to query `3.0 km` and `8.0 km` swaths when `has_b == False`.

### B4 (MAJOR — `SWARM_IT_RULES.md` Governance & Portability)
- **Citations:** Lane root (`mh370_100m_mc_master_grid/`), `src/mh370_100m/arc_grid.py:17`, `src/mh370_100m/mc_engine.py:29,328,329`, `tests/test_master_grid.py:18`
- **Findings:**
  1. **No git repository** initialized in the lane (`fatal: not a git repository` on M4), **no `FREEZE.md`** committed before unblinding (violates Rule 7), **no `ASSUMPTIONS.md`** (violates Rule 3), and **no `STATUS.md`**.
  2. Hardcoded M4 absolute paths (`Path.home() / "dev/agy_swarm_m4_1213/..."`) in `arc_grid.py:17`, `mc_engine.py:29,328,329`, and `tests/test_master_grid.py:18` prevent running `pytest` or importing the package on any other host without overriding paths via env var / CLI flag.
- **Required Fix:** Initialize a standalone git repo in the lane, write `ASSUMPTIONS.md` and `FREEZE.md` (documenting the expanded grid and fixes before rerunning), parameterize data/dependency paths via environment variables with defaults, and verify a clean `git clone` rerun.

---

## 3. Minor Issues (Fix in Same Revision)

1. **`VIIRS ON` Table Uses `VIIRS OFF` Fork A/B Split (`src/mh370_100m/mc_engine.py:439-442,463,491`):** `_build_top_rows` computes `fork_a_share_pct` from `blk_fork_a_share` (derived from `VIIRS OFF` `prior_a_only`/`prior_b_only`) even for `top10_viirs`. Pass the scenario-specific survival arrays into `_build_top_rows`.
2. **Fork B Drift Likelihood Evaluated at Arc-Projected Latitude `(s_b, 0)` (`src/mh370_100m/mc_engine.py:198`):** `lat_b` is interpolated along the 7th Arc (`d = 0`) rather than at actual impact location `(s_b, d_b)`. Across `viable_endpoints.npz`, `lat_true - lat_arc` spans `[-1.370°, +0.778°]` (median `-0.563°`). Either evaluate drift likelihoods at true impact latitude `(s_b, d_b)` or explicitly justify the arc-crossing parameterization in `ASSUMPTIONS.md`.
3. **Expand Regression Tests (`tests/test_master_grid.py`):** Add permanent pytest tests for B1 (out-of-grid mass `< 0.5%`), B2 (`pod_atsb_oi18` pixel-level consistency), and B3 (`has_bathy` flag and `r3`/`r8` fallback).

---

## Final Verdict

**`VERDICT: REVISE`**

The vectorized 100M-sample MC architecture, synthetic controls, and bit-exact determinism on M4 are clean and fast (`58.89 s`, `< 1 GiB` RSS). However, the silent `22.48%` Fork B domain truncation (`B1`) materially biases the headline `P_det_total`, `P_det_ForkB`, posterior flip, and Top-10 squares; `mc_engine.py:358` introduces a `+0.61 pp` spatial-aggregation error in `P_det_ATSB_plus_OI2018` (`B2`); the `-4800 m / 3.0°` fallback disclosure is inaccurate for `-35 NM` NW squares (`B3`); and `git` / `FREEZE.md` / `ASSUMPTIONS.md` are missing (`B4`). Fix B1–B4, rerun from a clean `git clone` on M4, and resubmit for R2.
