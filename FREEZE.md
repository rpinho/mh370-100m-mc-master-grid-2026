# FREEZE.md — Pre-Unblinding R2 Protocol Freeze

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**

This freeze commits all R1 Referee (`REFEREE_R1.md`) fixes (B1–B4 + Minor 1–2) prior to executing the R2 `100,000,000`-sample vectorized Monte Carlo on M4:
- **B1:** Expanded grid `s ∈ [-360, +500] NM`, `d ∈ [-80, +140] NM`; explicit out-of-grid mass tracking + pytest gate `< 0.5%`.
- **B2:** Pixel-level `pod_atsb_oi18` in `arc_grid.py` + pytest Jensen consistency gate.
- **B3:** Honest `has_bathy` flag (`NaN`/`N/A` outside GMRT tiles) + exact `3.0 km` / `8.0 km` Armada center-cell fallback + pytest monotonicity gate.
- **B4:** Standalone git repo + `MH370_DATA_ROOT` portability + `ASSUMPTIONS.md`, `FREEZE.md`, `STATUS.md`.
- **Minor 1 & 2:** Scenario-specific Fork A/B survival split for `VIIRS ON` + exact impact latitude `(s_b, d_b)` evaluation for Fork B.
- **Pre-Unblinding Gates:** Synthetic Control 1 (`|P_det err| < 1e-12`), Control 2 (`POD=1` leakage `== 0.0`), Control 3 (`>= 90%` Top-10 recovery of planted steep-escarpment wrecks), and `8/8` `pytest` passing.
