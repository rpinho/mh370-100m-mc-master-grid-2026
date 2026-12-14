# LAUNCH_FACTS.md — MH370 100M Vectorized Master Grid (R2)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**
> **DO NOT POST, TWEET, OR PUBLISH EXTERNALLY UNTIL RICARDO EXPLICITLY LIFTS THE EMBARGO.**

- **Method Transfer:** Inspired by and upgraded from `github.com/byrohan/earhart` (100M-flight Bayesian search + negative-evidence conditioning + `10 × 10 NM` priority squares).
- **Scale & Zero Truncation:** True **`100,000,000` (`1e8`)** single-run vectorized MH370 samples (`20 × 5M` float32 chunks, `86.06 s` on M4, `1,077.9 MiB` peak RSS) on an expanded `2 × 2 NM` 7th-Arc curvilinear grid (`430 × 110 = 47,300` cells, `s ∈ [-360, +500] NM`, `d ∈ [-80, +140] NM`; **`0.0000%` Fork B drop**, **`0.0098%` Fork A drop**).
- **Headline Analog to Earhart's `31%`:** All past MH370 sonar searches combined (ATSB 4-layer 5 m pixel mosaic + OI 2018 + OI 2025–26 Armada Phases 1–4, with pixel-exact GMRT slope-degraded POD) had a cumulative detection probability of **`P_det_total = 75.97%`** (`24.03%` chance MH370 is still unfound inside the 7th-Arc corridor).
  - Campaign breakdown: ATSB Phase-2 alone = **`54.22%`**, + OI 2018 (pixel-exact) = **`74.97%`**, + OI 2025–26 Armada = **`75.97%`** (vs naive flat-POD **`80.07%`** — steep Broken Ridge terrain costs `4.10 pp` of real POD).
  - By flight mode: **`Fork A` (Unpiloted Spiral Dive) = `89.33%`** cleared vs **`Fork B` (Piloted Controlled Glide) = `35.91%`** cleared.
  - With Ulich & Bodin `18:55:37Z` VIIRS fix (`37.36°S`): **`P_det_total = 69.95%`** (`w=1.0`) / **`72.89%`** (`w=0.5`).
- **The MH370 Negative-Evidence Flip:** Failed searches flip the odds from `75% Fork A / 25% Fork B` pre-search to **`33.31% Fork A / 66.69% Fork B`** post-search (Unified Ledger median: **`59.25% Fork B`**, **`39.87% Fork A`**, **`0.73% Ulich/Bodin VIIRS`**, **`0.00% WSPR/Northern`**).
- **Top 10 `10 × 10 NM` Priority Squares (Baseline, `VIIRS OFF`):** All 10 are completely unsearched (`0.0%` prior sonar POD), holding **`14.43%`** of remaining posterior (`Top 20` = `24.61%`), led by **`SQ01_B_32.6S` (`-32.6388°S, 97.3478°E`, `+65 NM` SE of Arc 7, `1.821%`, `14/18` consensus votes)**.
- **Verification:** Pre-unblinding synthetic controls `100%` passed (`8.33e-17` `P_det` err, `0.0` POD=1 leakage, `98.0%` Top-10 recovery of planted steep-escarpment wrecks); `pytest` `8/8` (`100%`) passing; fresh `git clone` bit-for-bit match verified on M4.
