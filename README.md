# MH370 100-Million-Sample Vectorized Bayesian Master Grid (`mh370-100m-mc-master-grid-2026`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25172634.svg)](https://doi.org/10.5281/zenodo.25172634)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**

A pre-registered ([`FREEZE.md`](FREEZE.md)), **100,000,000-sample (`1e8`) zero-truncation vectorized Bayesian search-priority synthesis** for Malaysia Airlines Flight MH370 combining exact Inmarsat-3F1 7th-Arc curvilinear coordinates (`s ∈ [-360, +500] NM`, `d ∈ [-80, +140] NM`, `2 × 2 NM` fine cells), multi-observable physical likelihoods evaluated at exact impact latitude, and pixel-level negative-evidence conditioning across **all** past underwater sonar searches (ATSB Phase-2 4-layer 5 m AusSeabed mosaic + GMRT terrain-degraded POD + Ocean Infinity 2018 + Ocean Infinity 2025–26 Armada Phases 1–4).

> **Scope & Respect Note:** This repository is strictly a Bayesian negative-evidence search-priority synthesis designed to maximize expected probability gained per square nautical mile of future seabed search. It does **not** claim that MH370 has been found or solved. Out of respect for the passengers, crew, and families of MH370, all findings are presented neutrally with explicit uncertainty bounds, sensitivity branches, and honest bathymetry-coverage disclosures ([`GRIEF.md`](GRIEF.md)).

## Headline Numbers (Blind Referee R2 `VERDICT: ACCEPT`, Commit `9c200c9`)

- **Scale & Zero Truncation:** **`100,000,000`** (`1e8`) single-run vectorized samples (`75,000,000` Fork A + `25,000,000` Fork B) on an expanded `2 × 2 NM` 7th-Arc curvilinear grid (`430 × 110 = 47,300` cells) with **`0.0000%` Fork B truncation** (`0.0098%` Fork A drop).
- **Cumulative Prior-Search Detection Probability (`P_det_total`, Baseline Fork A+B `75/25`, `VIIRS OFF`, terrain-degraded POD):** **`75.97%`** (`24.03%` remaining unfound inside the 7th-Arc corridor):
  - **ATSB Phase-2 alone:** **`54.22%`**
  - **ATSB + OI 2018 (pixel-exact):** **`74.97%`**
  - **ATSB + OI 2018 + OI 2025–26 Armada Phases 1–4:** **`75.97%`** (**`+1.00 pp`** Armada gain; vs naive flat-POD **`80.07%`** — steep Broken Ridge terrain costs `4.10 pp` of effective POD)
  - **By flight mode:** **`Fork A` (Unpiloted Spiral Dive) = `89.33%`** cleared vs **`Fork B` (Piloted Controlled Glide) = `35.91%`** cleared (`64.09%` untouched)
  - **Sensitivity branch (`VIIRS ON`, Ulich & Bodin `18:55:37Z` fix → `37.36°S`, `w = 1.0`):** **`69.95%`**
- **Negative-Evidence Posterior Flip:** Conditioned on failed past searches, the `Fork A / Fork B` odds flip from **`75% / 25%`** pre-search to **`33.31% Fork A / 66.69% Fork B`** post-search (Unified Hypothesis Ledger median: **`59.25% Fork B`**, **`39.87% Fork A`**, **`0.73% Ulich/Bodin VIIRS`**, **`0.00% WSPR/Northern`**).
- **Top 10 `10 × 10 NM` Priority Squares (Baseline, `VIIRS OFF`):** Capture **`14.43%`** of the remaining posterior (`Top 20` = `24.61%`), all **`0.0%` previously searched**, led by **`SQ01_B_32.6S`** at **`32.6388°S, 97.3478°E`** (`+65 NM` SE of Arc 7, **`1.821%`** posterior share, `14/18` consensus votes).

![MH370 100M Priority Squares](figures/fig1_mh370_100m_priority_squares.png)

## Method Lineage & Statistical Refinements

This study credits **`@byrohanphilip`** and [`github.com/byrohan/earhart`](https://github.com/byrohan/earhart) for the negative-evidence Bayesian search-grid framing, corridor-aligned `10 × 10 NM` priority squares, multi-variant consensus ranking, and unified hypothesis ledger architecture. In adapting the framework to MH370, we introduce **four concrete statistical and numerical refinements** addressing edge cases identified in the original Earhart implementation:

1. **Bounded-probability draws (relabeling invariance):** Uses uniform/Beta sampling on `[0, 1]` probabilities (`P_det`, mixture weights) instead of log-uniform sampling, reserving log-uniform draws strictly for unbounded positive Bayes factors (`BF > 0`).
2. **Joint physical trajectory sampling:** Samples coupled observables (7-arc BTO+BFO, 4D NCEP R2 winds, B777-200ER fuel burn, drift) from joint physical flight trajectories rather than multiplying 20+ independent interval factors, paired with leave-one-out and heavy-tailed Student-$t$ sensitivity checks.
3. **Clean forward negative-evidence conditioning:** Stores the exact pre-search prior $\pi_{i,j}$ and conditions forward via $\pi_{i,j} \cdot (1 - \text{POD}_{i,j})$ rather than recovering the prior via numerically unstable back-division by `1 - fs`.
4. **Sharp sonar boundaries (no post-conditioning blur):** Renders the exact un-blurred post-search posterior (never applying spatial Gaussian blur after multiplying by `1 - POD`), preventing probability mass from bleeding back into cleared sonar swaths.

## Verification & Reproduction

- **Pre-unblinding synthetic controls:** `100%` passed (`|P_det_err| = 8.33e-17`, `0.0` POD=1 leakage, `98.0%` Top-10 recovery of planted steep-escarpment wrecks).
- **Permanent regression suite:** `8/8` `pytest` passing, locking B1 zero-truncation (`< 0.5%`), B2 pixel-level Jensen consistency, and B3 honest `NaN`/`N/A` bathymetry flags and `3 km ≤ 5.5 km ≤ 8 km` Armada monotonicity.
- **Documentation:** [`FREEZE.md`](FREEZE.md), [`ASSUMPTIONS.md`](ASSUMPTIONS.md), [`RESULTS.md`](RESULTS.md), [`GRIEF.md`](GRIEF.md), [`REFEREE_R1.md`](REFEREE_R1.md), [`REFEREE_R2.md`](REFEREE_R2.md), [`STATUS.md`](STATUS.md), and [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

```bash
# Run the permanent regression test suite (8/8 passing when MH370_DATA_ROOT is available)
export MH370_DATA_ROOT=/path/to/mh370_data_workspace
PYTHONPATH=src pytest -v

# Re-run the full 100,000,000-sample engine and regenerate Figure 1
PYTHONPATH=src python -m mh370_100m.mc_engine
PYTHONPATH=src python -m mh370_100m.plot_priority_map
```

## Citation

If you use this Bayesian search-priority synthesis, code, or results, please cite:

> Pinho, R. (2026). *MH370 100-Million-Sample Vectorized Bayesian Master Grid and Exact Negative-Evidence Search Conditioning* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25172634 (Concept DOI: https://doi.org/10.5281/zenodo.25172633)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599)).
- **AI Assistance:** AI coding and analysis assistants were used under human direction to help draft vectorized Monte Carlo code, implement unit tests, perform clean-room verification checks, and prepare documentation. All scientific framing, pre-registered acceptance criteria, physical checks, and final review decisions remain the responsibility of the human author.

## License

Licensed under [CC-BY-4.0](LICENSE).
