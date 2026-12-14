# STATUS.md — `mh370_100m_mc_master_grid`

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**

- **Stage:** Blind Referee R2 **`VERDICT: ACCEPT`** (audited commit `9c200c9`; released to public GitHub & Zenodo under **HARD SOCIAL EMBARGO**).
- **R1 Audit Items Resolved:**
  - `B1` (CRITICAL — `22.48%` Fork B truncation): Fixed (`s ∈ [-360, +500] NM`, `d ∈ [-80, +140] NM`, `dropped_fork_b_weight_frac = 0.0000`, `dropped_fork_a_weight_frac = 0.000098`, permanent pytest gate).
  - `B2` (MAJOR — `+0.61 pp` `P_det_ATSB_plus_OI2018` aggregation bias): Fixed (pixel-level `sum_s_atsb_oi18` in `arc_grid.py`, permanent pytest Jensen gate).
  - `B3` (MAJOR — `-4800 m / 3.0°` placeholders & `r3`/`r8` fallback): Fixed (`NaN`/`N/A` + `has_bathy_pct` column, accurate `GRIEF.md` `-32.0°S` disclosure, exact `3.0 km`/`8.0 km` center queries, permanent pytest gate).
  - `B4` (MAJOR — governance & portability): Fixed (standalone `.git`, `FREEZE.md`, `ASSUMPTIONS.md`, `STATUS.md`, `MH370_DATA_ROOT` env var).
  - `Minor 1 & 2`: Fixed (scenario-specific `VIIRS ON` Fork A/B split + exact impact latitude `(s_b, d_b)` evaluation).
- **Tests:** `8/8` `pytest` passing (`1.04 s` on M4); fresh `git clone` rerun bit-for-bit identical.
