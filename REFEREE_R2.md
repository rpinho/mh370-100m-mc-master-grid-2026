# REFEREE_R2.md — Clean-Room Re-Audit of `mh370_100m_mc_master_grid`

- **Audit Date (UTC):** 2026-12-14
- **Audited Commits:** Pre-unblinding freeze `a257567` → Unblinded R2 results `9c200c9` (standalone `.git` repo verified across independent environments)
- **Referee Mode:** Blind `CLEAN_ROOM` (independent isolated compute environment)
- **Social Embargo:** Honored (`SOCIAL EMBARGO: no X/social until Ricardo's green light.`)
- **FINAL VERDICT:** **`VERDICT: ACCEPT`**

---

## 1. Resolution of R1 Blocking & Minor Items

| Item | Status | Exact Code / Test / Output Verification |
|---|---|---|
| **B1 (CRITICAL):** `22.48%` Fork B domain truncation | **FIXED** | `src/mh370_100m/arc_grid.py:72-73` expanded to `s ∈ [-360, +500] NM` (`NS = 430`), `d ∈ [-80, +140] NM` (`ND = 110`). `src/mh370_100m/mc_engine.py:150-162,236-240` audits exact out-of-grid likelihood-weighted mass: **`dropped_fork_b_weight_frac = 0.0000`** (`0.0000%`), **`dropped_fork_a_weight_frac = 0.000098`** (`0.0098%`). Locked by `tests/test_master_grid.py:79-86` (`test_b1_zero_truncation_regression`). Top-10 blocks (`block_si ∈ [57, 68]`, `block_di ∈ [4, 15]`) sit cleanly inside `[0..85] × [0..21]` with zero boundary pileup; three previously truncated squares (`SQ06_B_32.0S`, `SQ07_B_31.6S`, `SQ09_B_32.5S`) now enter Top 10. |
| **B2 (MAJOR):** `+0.61 pp` Jensen error in `P_det_ATSB_plus_OI2018` | **FIXED** | `src/mh370_100m/arc_grid.py:277,300,337,362` accumulates pixel-level `s_atsb_oi18 = (1 - p_atsb) * (1 - p_oi18)` and exposes `grid.pod_atsb_oi18`; `src/mh370_100m/mc_engine.py:392-393` consumes it directly. Locked by `tests/test_master_grid.py:89-100` (`test_b2_pixel_level_atsb_oi18_jensen_consistency`). `P_det_ATSB_plus_OI2018 = 74.97%` vs `P_det_ALL = 75.97%` (`+1.00 pp` Armada gain). |
| **B3 (MAJOR):** `-4800 m / 3.0°` placeholders, `GRIEF.md` disclosure, `r3`/`r8` fallback | **FIXED** | `src/mh370_100m/arc_grid.py:324-327` sets `np.nan` where `has_bathy == False`; `src/mh370_100m/arc_grid.py:320-322,342-343` queries exact `3.0 km` and `8.0 km` Armada swaths at cell centers; `src/mh370_100m/mc_engine.py:486-538` emits `has_bathy_pct` and `null`/`N/A` in JSON/CSV; `RESULTS.md:49-62` and `GRIEF.md:6` accurately distinguish `|d| > 40 NM` vs north of `-32.0°S` (`SQ02_B_31.7S`, `SQ03_B_31.6S`). Locked by `tests/test_master_grid.py:103-119` (`test_b3_honest_bathy_flag_and_r3_r8_monotonicity`). |
| **B4 (MAJOR):** Standalone `.git`, `FREEZE.md`, `ASSUMPTIONS.md`, `STATUS.md`, portability | **FIXED** | Standalone git repo verified (`a257567` pre-unblinding freeze committing `FREEZE.md`, `ASSUMPTIONS.md`, code, and tests BEFORE unblinded results commit `9c200c9`); `src/mh370_100m/arc_grid.py:18-42` resolves paths via `MH370_DATA_ROOT` with portable fallback. |
| **Minor 1:** `VIIRS ON` Fork A/B split | **FIXED** | `src/mh370_100m/mc_engine.py:470-482,502-542` computes and passes scenario-specific `blk_fork_a_viirs` (`SQ05_B_36.1S` = `0.2 / 99.8%`, `SQ08_B_34.6S` = `0.0 / 100.0%`). |
| **Minor 2:** Fork B impact latitude `(s_b, d_b)` | **FIXED** | `src/mh370_100m/mc_engine.py:200-202,217-220` evaluates drift likelihoods at exact impact latitude `lat_arc + (d * nn) / 60` for both Fork A and Fork B. |

---

## 2. Independent Fresh-Clone Verification on M4 (`9c200c9`)

- **Clean `git clone`** into an isolated temporary directory at `9c200c9`:
  - Pre-run `pytest -v`: **`8/8` PASSED** (`1.10 s`).
  - Full `100,000,000`-sample `mc_engine` rerun: **`86.92 s` MC**, **`1,076.2 MiB` peak RSS** (saved `86.06 s`, `1,077.9 MiB`).
  - Post-run `pytest -v`: **`8/8` PASSED** (`1.05 s`).
  - **Diff against committed `9c200c9` artifacts:**
    - `results/master_grid_results.json` (excluding `mc_elapsed_sec`, `peak_rss_mib`): **`[]` (0 diffs, bit-for-bit identical)**.
    - `results/top10_priority_squares.csv`: **IDENTICAL**.
    - `results/top10_priority_squares_viirs_on.csv`: **IDENTICAL**.
    - Cross-host SHA-256 of `results/master_grid_results.json`: **`76604ba5bb18b538589fbe3c4d7770b97ca0773f3d0c971346d561313c446fe8`** (identical).
- **Verified Headline Untruncated R2 Numbers:**
  - `mc_total_samples = 100,000,000` (`75,000,000` Fork A + `25,000,000` Fork B), `dropped_fork_b_weight_frac = 0.0000%`, `dropped_fork_a_weight_frac = 0.0098%`.
  - Synthetic controls: `control1_pdet_abs_err = 8.33e-17`, `control1_post_sum_err = 0.0`, `control2_pod1_max_leakage = 0.0`, `control3_steep_wreck_top10_recovery_rate = 98.0%` (`196/200`).
  - Cumulative `P_det_total` (Baseline `Fork A+B 75/25`, `VIIRS OFF`, Terrain POD): **`75.97%`** (`ATSB 54.22%`, `ATSB+OI18 74.97%`, `+1.00 pp` Armada; `Fork A 89.33%` vs `Fork B 35.91%`; `VIIRS ON w=1.0 = 69.95%`).
  - Negative-evidence flip: `75.00% / 25.00%` → **`33.31% Fork A / 66.69% Fork B`** (exact arithmetic check `0.080025 / (0.080025 + 0.160225) = 33.309% / 66.691%`).
  - Top-10 baseline `10 × 10 NM` squares: **`14.43%`** remaining posterior (`Top 20` = **`24.61%`**), all `0.0%` prior POD, all honestly flagged `has_bathy_pct = 0.0%` (`N/A`).

---

## Final Verdict

**`VERDICT: ACCEPT`**

All four R1 blocking issues (B1–B4) and both minor issues are cleanly fixed, protected by permanent `pytest` regression tests (`8/8` passing), and verified bit-for-bit on a fresh `git clone` `100,000,000`-sample rerun on M4 (`9c200c9`). `SOCIAL EMBARGO` remains strictly in force until Ricardo's explicit green light.
