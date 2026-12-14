# RESULTS.md — MH370 100-Million-Sample Vectorized Master Grid & Negative-Evidence Search Conditioning (R2)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**
> **Method Lineage:** Direct transfer & statistical upgrade of `github.com/byrohan/earhart` (`@byrohanphilip`).
> **R1 → R2 Revisions Applied:** Expanded zero-truncation grid (`s ∈ [-360, +500] NM`, `d ∈ [-80, +140] NM`, `0.0000%` Fork B drop, `0.0098%` Fork A drop), pixel-exact `P_det_ATSB_plus_OI2018`, honest `has_bathy` / `N/A` disclosure + exact `3 km`/`8 km` Armada center fallback, standalone git + `MH370_DATA_ROOT` portability, exact impact latitude `(s_b, d_b)` evaluation, and scenario-specific `VIIRS ON` Fork A/B splits.
> **Compute Host:** M4 (`100,000,000` samples in `20 × 5M` vectorized float32 chunks, `86.06 s`, `1,077.9 MiB` peak RSS; `2 × 2 NM` master grid = `430 × 110 = 47,300` cells; `10 × 10 NM` priority squares = `86 × 22 = 1,892` blocks).

---

## 1. Pre-Unblinding Synthetic Controls & Regression Suite — ALL PASSED (`8/8` `pytest` 100%)
- **Control 1 (Exact Bayesian Conditioning Identity):** `|P_det_computed - P_det_exact| = 8.33e-17` (`< 1e-12`), `|sum(P_post) - 1.0| = 0.0`.
- **Control 2 (Zero-Leakage Complete Clearance Null):** `max(P_post inside POD=1.0 mask) = 0.0`.
- **Control 3 (Planted Hidden Wreck in Steep `≥ 15°` Escarpment, `N = 200` trials):** **`98.0%` Top-10 `10 × 10 NM` Recovery Rate** (`>= 90%` gate).
- **R1 Regression Gates (`pytest` 8/8):**
  - `test_b1_zero_truncation_regression`: `dropped_fork_b_weight_frac = 0.0000` (`< 0.5%`), `dropped_fork_a_weight_frac = 0.000098` (`< 0.5%`).
  - `test_b2_pixel_level_atsb_oi18_jensen_consistency`: `pod_atsb_oi18 <= pod_total_ind` everywhere and matches identically where `oi2526_frac == 0`.
  - `test_b3_honest_bathy_flag_and_r3_r8_monotonicity`: `NaN` depth/slope wherever `has_bathy == False` (zero placeholders) and exact `pod_total_r3 <= pod_total_ind <= pod_total_r8` everywhere.

---

## 2. Exact Cumulative Prior-Search Detection Probability (`P_det_total`) — The MH370 Analog of Earhart's `31%`

| Scenario / Search Campaign | `P_det_total` | `P(Still Unfound)` | Notes |
|---|---:|---:|---|
| **Baseline (`Fork A+B 75/25`, `VIIRS OFF`, Terrain POD):** | | | |
| — ATSB Phase-2 alone (4-layer 5 m pixel mosaic) | **54.22%** | 45.78% | Exact 5 m union (`120,537 km²`), fixing `+64.88%` WFS inflation |
| — ATSB Phase-2 + OI 2018 (pixel-exact Hugin AUV) | **74.97%** | 25.03% | Exact pixel-level `1 - mean((1-p_atsb)(1-p_oi18))` |
| — **ALL Searches (ATSB + OI 2018 + OI 2025–26 Armada)** | **75.97%** | **24.03%** | **Headline MH370 analog of `byrohan/earhart`'s `31%`** (`+1.00 pp` from Armada) |
| — All Searches (Naive Flat POD `0.90/0.85/0.90`) | 80.07% | 19.93% | Steep Broken Ridge terrain costs **`4.10 pp`** of real POD |
| — All Searches (Correlated POD / Steep-10° POD) | 69.02% / 73.43% | 30.98% / 26.57% | Conservative terrain-correlation & shadowing bounds |
| **Fork A Only (Unpiloted Spiral Dive)** | **89.33%** | **10.67%** | 89.3% already cleared; residual lies in steep escarpments/holidays |
| **Fork B Only (Piloted Controlled Glide SE/NW)** | **35.91%** | **64.09%** | Nearly two-thirds of the untruncated glide zone is untouched |
| **Sensitivity: Ulich & Bodin `18:55:37Z` VIIRS ON (`w=0.5` / `w=1.0`)** | **72.89% / 69.95%** | **27.11% / 30.05%** | Shifts mass to `37.36°S` (ATSB-only; never re-cleared by OI) |

### The MH370 Negative-Evidence Flip (Direct Parallel to Earhart's West → East Flip)
- **Pre-search prior:** `75.00% Fork A (Unpiloted)` vs `25.00% Fork B (Piloted Controlled Glide)`.
- **Post-search posterior (after `P_det_A = 89.33%` vs `P_det_B = 35.91%`):** **`33.31% Fork A` vs `66.69% Fork B`**!
- **Unified Hypothesis Ledger (`200,000` draws, relabeling-invariant uniform probabilities + log-uniform Bayes factors):**
  - `H2: Fork B (Piloted Controlled Glide)` = **59.25%** median (`[35.1%, 79.8%]` 5–95%)
  - `H1: Fork A (Unpiloted Spiral Dive)` = **39.87%** median (`[19.6%, 63.7%]` 5–95%)
  - `H3: Ulich/Bodin 18:55:37Z VIIRS Track (37.36°S)` = **0.73%** median (`[0.26%, 2.04%]`, penalized by 14-night look-elsewhere base rate & WA beach negative evidence)
  - `H4: WSPR / Northern Route / Unphysical Claims` = **0.00%** median (falsified by 7-arc BTO+BFO + drift + WSPR physics null)

---

## 3. Top 10 `10 × 10 NM` MH370 Priority Search Squares (Baseline Fork A+B, `VIIRS OFF`)
Each square is `10 × 10 NM` (`100 sq NM = 342.99 km²`), aligned with the 7th Arc (`00:19:29Z`). Together the Top 10 (`1,000 sq NM = 3,430 km²`) capture **`14.43%`** of the entire remaining untruncated posterior (`Top 20` = **`24.61%`**), with **`13–14 / 18`** structural-variant consensus votes and **`0.0%`** prior sonar clearance.

*Note on bathymetry:* All Top 10 baseline squares have `has_bathy_pct = 0.0%` (`N/A`, outside the 7 AusSeabed/GMRT `S32_33..S38_39` tile bounds: `SQ01, SQ04–SQ10` lie east of `+40 NM` and `SQ02, SQ03` lie north of `-32.0°S`).

| Rank | Square ID | Center Lat (°S) | Center Lon (°E) | Cross-Arc `d` (NM) | Post. Prob (%) | 18-Var Votes | Fork A / B (%) | `has_bathy` | Depth / Slope | Prior Sonar POD (%) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| **1** | `SQ01_B_32.6S` | **-32.6388** | **97.3478** | `+65.0` | **1.821%** | `14/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **2** | `SQ02_B_31.7S` | **-31.6801** | **95.7251** | `-35.0` | **1.781%** | `14/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **3** | `SQ03_B_31.6S` | **-31.5577** | **95.8504** | `-35.0` | **1.522%** | `13/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **4** | `SQ04_B_32.5S` | **-32.5307** | **97.1972** | `+55.0` | **1.517%** | `14/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **5** | `SQ05_B_32.8S` | **-32.7717** | **97.2140** | `+65.0` | **1.334%** | `14/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **6** | `SQ06_B_32.0S` | **-31.9606** | **98.2624** | `+75.0` | **1.317%** | `13/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **7** | `SQ07_B_31.6S` | **-31.6151** | **98.0852** | `+55.0` | **1.316%** | `13/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **8** | `SQ08_B_32.7S` | **-32.6625** | **97.0643** | `+55.0` | **1.301%** | `14/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **9** | `SQ09_B_32.5S` | **-32.5127** | **97.4731** | `+65.0` | **1.265%** | `13/18` | `0.0 / 100.0` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |
| **10** | `SQ10_B_33.0S` | **-33.0483** | **96.6671** | `+55.0` | **1.258%** | `13/18` | `0.1 / 99.9` | `0.0%` | `N/A (outside GMRT tile bounds)` | **0.0%** |

---

## 4. Sensitivity: Top 10 `10 × 10 NM` Priority Squares WITH Ulich & Bodin `18:55:37Z` VIIRS Fix (`VIIRS ON`, Full `w=1.0`)
If the `18:55:37Z` Suomi-NPP VIIRS DNB point of light (`TT = 185.84°`, `M0.828`, `χ²_red = 1.11`, 7th-Arc impact `37.36°S, 89.53°E`) is accepted at full weight (`P_det_total = 69.95%`), the Top 10 squares (`19.18%` cumulative posterior, scenario-specific Fork A/B split) are led by steep `25°–32°` ATSB-only squares right on `37.4°S–37.6°S` plus two southern Fork B glide squares (`#5` and `#8`):

| Rank | Square ID | Center Lat (°S) | Center Lon (°E) | Cross-Arc `d` (NM) | Post. Prob (%) | Fork A / B (%) | `has_bathy` | Depth (m) | Max Slope (°) | Prior Sonar POD (%) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1** | `SQ01_A_37.4S` | **-37.3770** | **89.5233** | `+5.0` | **2.662%** | `100.0 / 0.0` | `100.0%` | `-3857` | `25.2°` | `83.3%` (ATSB only) |
| **2** | `SQ02_A_37.6S` | **-37.5783** | **89.1878** | `+5.0` | **2.615%** | `100.0 / 0.0` | `100.0%` | `-3654` | `32.2°` | `83.0%` (ATSB only) |
| **3** | `SQ03_A_37.5S` | **-37.4780** | **89.3560** | `+5.0` | **2.442%** | `100.0 / 0.0` | `100.0%` | `-3772` | `27.7°` | `85.5%` (ATSB only) |
| **4** | `SQ04_A_37.3S` | **-37.2754** | **89.6899** | `+5.0` | **2.202%** | `100.0 / 0.0` | `100.0%` | `-3891` | `29.3°` | `82.4%` (ATSB only) |
| **5** | `SQ05_B_36.1S` | **-36.0721** | **93.0828** | `+55.0` | **1.963%** | `0.2 / 99.8` | `16.0%` | `-4013` | `1.3°` | `10.8%` (Armada edge) |

![MH370 100M Priority Squares](figures/fig1_mh370_100m_priority_squares.png)
