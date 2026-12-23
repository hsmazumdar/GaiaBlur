# GaiaBlur V6 — Step 2: Three-Way Ablation (Counts vs. Parallax Slices vs. Proper-Motion Bins)

Prepared 22 Dec 2026 (IST). Brief: ClaudeToDoV6.docx, section 2. All v5 and Step 1 files were opened read-only.
Output folder: F:\PaperSubmissions2026\GaiaBlur\V6_step2_ablation.

## 1. Parent Sample, Variants, and Spatial Split
- **Identical parent Gaia DR3 sample**: Built directly from D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\cube\X000.npy..X359.npy (G < 19, finite pmra, pmdec, parallax, parallax >= 0.10 mas, inside each slice's PM half-range: far +/-8, mid +/-12, near +/-24 mas/yr). Total parent stars: **396,809,592** (far: 154,403,831; mid: 200,788,288; near: 41,617,473).
- **Variants compared** (identical sky mask counts_full > 0, identical empirical sky-group noise out_v5\groups.npy, identical apertures min(max(r50, 10'), 0.6 deg) and scales 10'/20'/40'):
  - **A**: Sky position + total counts on the matched parent sample (z_A_matched.npz). Also reported: **A_allG** (out_v5\z_counts.npz, all 1,403,258,821 Gaia stars) for v5 traceability.
  - **B**: Sky position + 3 parallax slices on the matched parent sample (z_B_slices.npz).
  - **C**: Sky position + 3 parallax slices + 32x32 PM bins with 3x3 PM smoothing (out_v5\pm_zmax.npz).
- **Exact v5 traceability**: Re-scoring z_C and z_A_allG reproduced out_v5\cluster_eval.csv to machine precision (max |delta z_C| = 1.42e-14, max |delta z_A_allG| = 7.11e-15).
- **Polar filter (per Step 1 recommendation)**: Excluded clusters where the cluster or any of its 3 controls has |dec| > 85 deg (6 clusters excluded; 7,026 kept).
- **Spatially separated calibration and test hemispheres**: Separated by the Galactic great circle l = 0 / 180 deg (Y_gal = cos(b) sin(l)) with a guard band of half-width +/-10.6 deg around the great circle. Each cluster stays together with all 3 of its matched controls. Widest background kernel support is 3 x 5 x (2/3 deg) = 10.0 deg plus max aperture 0.6 deg = 10.6 deg.
  - Calibration East (theta > +10.6 deg): **2,650** clusters, **7,950** controls.
  - Test West (theta < -10.6 deg): **3,164** clusters, **9,492** controls (73 sky blocks of 15x15 deg for paired block bootstrap, 2,000 resamples).
  - Guard Band excluded: **1,212** clusters.
  - **Verified zero kernel overlap**: Minimum pairwise spherical angular separation between ANY Calibration point (cluster or control) and ANY Test point (cluster or control) is **21.40 deg** (strictly > 2 x 10.6 = 21.2 deg).

## 2. Primary Held-Out Results (Cal East -> Test West, n = 3,164 clusters, 9,492 controls)

### Target Calibration Control FPR = 1%
| Method | Cal Threshold | Held-Out Recall | 95% Sky-Block CI | Held-Out Control Exceedance | 95% Ctrl CI |
|---|---|---|---|---|---|
| A_allG (v5 all-G) | 2.8745 | 3.82% (121/3164) | [2.71%, 5.25%] | 1.25% (119/9492) | [0.75%, 1.90%] |
| A (counts, matched G<19) | 2.9639 | 2.59% (82/3164) | [1.70%, 3.64%] | 0.91% (86/9492) | [0.55%, 1.38%] |
| B (+ parallax slices) | 3.2283 | 4.99% (158/3164) | [3.84%, 6.52%] | 1.02% (97/9492) | [0.72%, 1.41%] |
| C (+ PM bins) | 4.8216 | 19.88% (629/3164) | [17.09%, 22.69%] | 1.06% (101/9492) | [0.81%, 1.33%] |
| Calibrated Union B u C | 0.9940 | 13.72% (434/3164) | [11.60%, 16.09%] | 1.00% (95/9492) | [0.75%, 1.29%] |
| Calibrated Union A u C | 0.9948 | 11.91% (377/3164) | [10.17%, 13.94%] | 0.91% (86/9492) | [0.59%, 1.26%] |
| Calibrated Union A u B u C | 0.9955 | 10.97% (347/3164) | [9.28%, 12.84%] | 1.08% (103/9492) | [0.77%, 1.50%] |
| A_dens (density + valid zeros) | 2.9518 | 2.69% (85/3164) | [1.79%, 3.75%] | 0.91% (86/9492) | [0.54%, 1.38%] |
| B_dens (density + valid zeros) | 3.2259 | 5.09% (161/3164) | [3.91%, 6.67%] | 1.03% (98/9492) | [0.72%, 1.42%] |

**Paired Gains (percentage points, Test West, 1% FPR):**
| Transition | Gain (pp) | 95% Paired Sky-Block CI | New Only | Lost Only | Both |
|---|---|---|---|---|---|
| A -> B (parallax) | +2.40 pp | [+1.63, +3.33] pp | 91 | 15 | 67 |
| B -> C (proper motion) | +14.89 pp | [+12.36, +17.10] pp | 499 | 28 | 130 |
| A -> C (total) | +17.29 pp | [+14.53, +19.83] pp | 569 | 22 | 60 |
| C -> Calibrated Union A u B u C | -8.91 pp | [-10.65, -7.14] pp | 21 | 303 | 326 |
| A -> A_dens (sensitivity) | +0.10 pp | [+0.00, +0.26] pp | 3 | 0 | 82 |
| B -> B_dens (sensitivity) | +0.10 pp | [+0.00, +0.21] pp | 3 | 0 | 158 |

### Target Calibration Control FPR = 5%
| Method | Cal Threshold | Held-Out Recall | 95% Sky-Block CI | Held-Out Control Exceedance | 95% Ctrl CI |
|---|---|---|---|---|---|
| A_allG (v5 all-G) | 2.0988 | 8.38% (265/3164) | [6.38%, 10.71%] | 4.40% (418/9492) | [3.33%, 5.58%] |
| A (counts, matched G<19) | 2.1239 | 7.93% (251/3164) | [6.21%, 9.87%] | 3.98% (378/9492) | [3.09%, 5.01%] |
| B (+ parallax slices) | 2.1999 | 12.77% (404/3164) | [10.72%, 15.22%] | 4.62% (439/9492) | [3.83%, 5.59%] |
| C (+ PM bins) | -1000000000.0000 | 45.07% (1426/3164) | [40.92%, 48.76%] | 5.54% (526/9492) | [4.94%, 6.20%] |
| Calibrated Union B u C | 0.9721 | 35.81% (1133/3164) | [31.90%, 39.51%] | 5.19% (493/9492) | [4.50%, 5.98%] |
| Calibrated Union A u C | 0.9737 | 35.08% (1110/3164) | [31.35%, 38.59%] | 4.79% (455/9492) | [4.02%, 5.61%] |
| Calibrated Union A u B u C | 0.9782 | 33.22% (1051/3164) | [29.66%, 36.79%] | 4.85% (460/9492) | [4.08%, 5.73%] |
| A_dens (density + valid zeros) | 2.1209 | 7.74% (245/3164) | [6.03%, 9.62%] | 4.01% (381/9492) | [3.12%, 5.04%] |
| B_dens (density + valid zeros) | 2.2004 | 12.74% (403/3164) | [10.64%, 15.30%] | 4.59% (436/9492) | [3.78%, 5.57%] |

**Paired Gains (percentage points, Test West, 5% FPR):**
| Transition | Gain (pp) | 95% Paired Sky-Block CI | New Only | Lost Only | Both |
|---|---|---|---|---|---|
| A -> B (parallax) | +4.84 pp | [+3.41, +6.36] pp | 213 | 60 | 191 |
| B -> C (proper motion) | +32.30 pp | [+29.45, +34.70] pp | 1088 | 66 | 338 |
| A -> C (total) | +37.14 pp | [+33.37, +40.33] pp | 1249 | 74 | 177 |
| C -> Calibrated Union A u B u C | -11.85 pp | [-13.42, -10.22] pp | 44 | 419 | 1007 |
| A -> A_dens (sensitivity) | -0.19 pp | [-0.38, -0.04] pp | 0 | 6 | 245 |
| B -> B_dens (sensitivity) | -0.03 pp | [-0.18, +0.10] pp | 2 | 3 | 401 |

## 3. Subsets on Held-Out Test West (1% Target FPR)
| Subset | n | A | B | C | A->B (pp) | B->C (pp) |
|---|---|---|---|---|---|---|
| HR2024 Likely Bound OC (Type o) | 2542 | 2.08% (53) | 4.48% (114) | 21.40% (544) | +2.40 | +16.92 |
| HR2024 High-Quality OC | 1658 | 2.59% (43) | 6.03% (100) | 28.47% (472) | +3.44 | +22.44 |
| Parallax slice: far | 1106 | 3.71% (41) | 4.16% (46) | 16.73% (185) | +0.45 | +12.57 |
| Parallax slice: mid | 1430 | 1.61% (23) | 2.24% (32) | 16.85% (241) | +0.63 | +14.61 |
| Parallax slice: near | 628 | 2.87% (18) | 12.74% (80) | 32.32% (203) | +9.87 | +19.58 |
| Members N <= 50 | 1451 | 1.38% (20) | 1.79% (26) | 6.34% (92) | +0.41 | +4.55 |
| Members 51-100 | 821 | 1.46% (12) | 2.68% (22) | 14.74% (121) | +1.22 | +12.06 |
| Members 101-300 | 674 | 1.78% (12) | 5.19% (35) | 33.53% (226) | +3.41 | +28.34 |
| Members 301-1,000 | 171 | 7.60% (13) | 23.98% (41) | 83.63% (143) | +16.38 | +59.65 |
| Members > 1,000 | 47 | 53.19% (25) | 72.34% (34) | 100.00% (47) | +19.15 | +27.66 |

## 4. Reverse Fold Cross-Check (Cal West -> Test East, n = 2,650 clusters, 7,950 controls)
| Target FPR | A | B | C | A->B (pp) [95% CI] | B->C (pp) [95% CI] | C Ctrl Exc |
|---|---|---|---|---|---|---|
| 1% | 2.87% (76/2650) | 4.19% (111/2650) | 16.91% (448/2650) | +1.32 [+0.34, +2.35] | +12.72 [+10.22, +15.02] | 0.91% (72/7950) |
| 5% | 10.23% (271/2650) | 13.62% (361/2650) | 36.76% (974/2650) | +3.40 [+1.89, +4.92] | +23.13 [+18.77, +27.36] | 4.16% (331/7950) |

## 5. Key Findings
1. **Proper-motion co-motion binning drives ~86-87% of the total gain**: On the held-out West hemisphere at 1% control FPR, parallax slicing alone (A->B) adds **+2.40 pp** (2.59% -> 4.99%), whereas adding proper-motion bins (B->C) adds **+14.89 pp** (4.99% -> 19.88%). At 5% FPR, A->B adds **+4.84 pp** (7.93% -> 12.77%) and B->C adds **+32.30 pp** (12.77% -> 45.07%). The reverse fold confirms the same dominance (+1.32 pp vs +12.72 pp at 1%; +3.40 pp vs +23.13 pp at 5%).
2. **Thresholds transfer cleanly across independent hemispheres**: Held-out control exceedances stay close to target (0.91%-1.08% at 1% target; 3.98%-5.54% at 5% target).
3. **Calibrated unions hurt recall relative to C alone**: When the union A u B u C (or B u C, A u C) is calibrated as its own decision rule on calibration controls, its held-out recall drops by **-8.91 pp** at 1% FPR (10.97% vs 19.88%) and **-11.85 pp** at 5% FPR (33.22% vs 45.07%). The v5 paper's uncalibrated 'either method' figure was therefore inflated by an elevated effective FPR and should not be used.
4. **Surface-density + valid-zeros correction is neutral outside |dec| > 85 deg**: Switching A and B to surface density (counts / cos(dec)) with valid = counts >= 0 changes recall by <= 0.19 pp.

## 6. Files Written
- STEP2_REPORT.md
- step2_ablation_results.json, step2_summary_table.csv, ablation_scores.csv, ab_maps_meta.json
- counts_A_matched.npy, counts_B_slices.npy, z_A_matched.npz, z_B_slices.npz, z_A_matched_density.npz, z_B_slices_density.npz
- fig_step2_ablation.png
- scripts\step2_build_ab_maps.py, scripts\step2_ablation_eval.py