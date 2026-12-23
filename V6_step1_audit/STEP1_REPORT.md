# GaiaBlur V6 — Step 1: reproduce and audit the v5 benchmark

Prepared 22 Dec 2026 (IST). Brief: ClaudeToDoV6.docx, section 1. All v5 inputs were opened read-only. Nothing was deleted, and the v5 drafts were not touched.
Output folder: F:\PaperSubmissions2026\GaiaBlur\V6_step1_audit (scripts in its scripts\ subfolder). Box copy: /workspace/gaia_v6/step1.

## 0. Inputs, configuration and commands used by v5
- Run folder: D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5. Log pm_blur.log: started 11 Dec 2026 23:52:57, finished 12 Dec 2026 01:04:05 IST.
- Command (from run_round3.bat): python pm_blur_run.py --out out_v5 --src out --noise empirical --stages pass2,eval,report --workers2 3
  - Pass 1 counts come from PMBlur-Now\out\counts_full.npy, refreshed after the round-3 deduplication.
- Code: D:\Gaia_Hsm\G3_Code\PMBlur-Now\pm_blur_run.py is identical (MD5 860BE090...) to OJAp_Submission\GitHub_mirror\04_pmblur\pm_blur_run.py.
  BlurDiag-Now\blur_diag_run.py is identical (MD5 BA76AECE...) to the mirror's 03_blurdiag copy.
- cluster_eval.csv: out_v5 copy and mirror copy are identical (MD5 4B2AE9006D00B6BFF1D884FDCD87C783).
- Catalogue: BlurDiag-Now\out_fullsky3\hunt_reffert_2023_clusters.csv (Hunt & Reffert 2023, VizieR J/A+A/673/A114).
- Controls: 3 per cluster, same Galactic latitude, longitude shifted by a random 2–10° either side, seed 17. Each control uses its cluster's slice, scale, aperture and proper motion.
- The earlier attempt's controls_reconstructed.csv has 21,096 rows (3 × 7,032), with |dl| between 2.0 and 10.0°.
- As a check, the saved counts-only z maps (out_v5\z_counts.npz) were recomputed from counts_full.npy with the unchanged v5 code. The NaN pattern is identical and the maximum difference is 0.0 at 10′, 20′ and 40′.

## 1. Recovery figures, AUC and Tables 3 and 4
Recomputed from cluster_eval.csv with the v5 eval logic:
- keep frac_data ≥ 0.8
- controls with fdc ≥ 0.8
- −inf treated as −1e9
- thresholds from numpy quantile(controls, 1 − fpr)
- detection means z > threshold

| Quantity | v5 paper | Recomputed | Exact counts |
|---|---|---|---|
| Clusters evaluated | 7,032 | 7,032 | — |
| Controls | 21,096 | 21,096 | — |
| 1% threshold: pm / counts | 4.7 / 3.0 | 4.7136 / 2.9523 | — |
| Recovery at 1%: pm vs counts | 19.1% vs 3.2% | 19.141% vs 3.200% | 1,346 / 7,032 vs 225 / 7,032 |
| Recovery at 5%: pm vs counts | 42.0% vs 9.1% | 42.008% vs 9.059% | 2,954 / 7,032 vs 637 / 7,032 |
| Either method, 1% / 5% | 20.3% / 45.5% | 20.336% / 45.535% | — |
| AUC: pm / counts | 0.69 / 0.56 | 0.6893 / 0.5623 | — |

Every headline number reproduces. The 80% coverage rule removed no clusters and no controls. The lowest cluster frac_data is 0.9745 (Theia_7591, dec +88.59°), and every control has fdc = 1.0.

**Table 3, rebuilt (by catalogued members; detection counts in brackets).** All rows match the paper.

| Members | n | pm 1% | counts 1% | pm 5% | counts 5% |
|---|---|---|---|---|---|
| ≤ 50 | 3,271 | 5.72% (187) | 1.71% (56) | 25.31% (828) | 6.57% (215) |
| 51–100 | 1,796 | 14.14% (254) | 2.17% (39) | 41.09% (738) | 7.41% (133) |
| 101–300 | 1,471 | 35.15% (517) | 2.65% (39) | 64.17% (944) | 10.20% (150) |
| 301–1,000 | 390 | 75.90% (296) | 9.49% (37) | 90.00% (351) | 18.21% (71) |
| > 1,000 | 104 | 88.46% (92) | 51.92% (54) | 89.42% (93) | 65.38% (68) |
| All | 7,032 | 19.14% (1,346) | 3.20% (225) | 42.01% (2,954) | 9.06% (637) |

**Table 4, rebuilt (by catalogued distance, 1% false-positive rate).** All rows match the paper.

| Distance (pc) | n | pm 1% | counts 1% |
|---|---|---|---|
| < 500 | 610 | 25.74% (157) | 3.77% (23) |
| 500–1,000 | 972 | 31.58% (307) | 1.54% (15) |
| 1,000–2,000 | 1,777 | 18.51% (329) | 1.46% (26) |
| 2,000–4,000 | 2,701 | 13.11% (354) | 2.30% (62) |
| > 4,000 | 972 | 20.47% (199) | 10.19% (99) |

By parallax slice at 1%, the result is far 16.6% vs 5.8% (n = 2,334), mid 15.7% vs 1.6% (n = 3,188) and near 30.2% vs 2.5% (n = 1,510). This matches the paper's 17/6, 16/2 and 30/3.

Files: recomputed_eval_results.json, detections_fpr1.csv.

## 2. Selection breakdown and subsets
| 2023 Type | Catalogue | Excluded (pm outside slice range) | Kept (evaluated) |
|---|---|---|---|
| o, open cluster | 6,818 | 96 | 6,722 |
| m, moving group | 228 | 23 | 205 |
| g, globular cluster | 121 | 16 | 105 |
| All | 7,167 | 135 | 7,032 |

- No catalogue entry lacks a proper motion.
- No entry was removed by the 80% coverage rule.
- 242 entries have parallax < 0.10 mas. slice_of puts them in the "far" slice.
- The kept entries (recno − 1) are the same sequence as cluster_eval idx.

Exclusions by type and slice:

| Type | far | mid | near |
|---|---|---|---|
| o | 17 | 4 | 75 |
| m | 4 | 8 | 11 |
| g | 13 | 3 | — |

**Hunt & Reffert 2024.** This catalogue was not in the known folders. It was downloaded from the VizieR mirror vizier.cfa.harvard.edu, table J/A+A/686/A42/clusters, and saved as hunt_reffert_2024_clusters.tsv (7,167 rows). All 7,032 evaluated entries matched by the internal ID.
- HR2024 describes its open clusters (Type o) as objects "compatible with bound (instantaneously self-gravitating) objects".
- So Type o in 2024 is taken as the "likely bound open-cluster" subset.
- HR2024 also defines a high-quality sample: median CMD class > 0.5 and CST > 5σ. That sample is reported as well.

2023 Type → 2024 Type, for the evaluated entries:

| 2023 \ 2024 | o | m | g | d | r |
|---|---|---|---|---|---|
| o (6,722) | 5,571 | 1,140 | 10 | 0 | 1 |
| m (205) | 48 | 80 | 0 | 61 | 16 |
| g (105) | 0 | 0 | 105 | 0 | 0 |

Evaluated entries by 2024 Type: o 5,619, m 1,220, g 115, d 61, r 17.

**Subset recovery.** The v5 global thresholds are used, set on all 21,096 controls.

| Subset | n | pm 1% | counts 1% | pm 5% | counts 5% | AUC pm / counts |
|---|---|---|---|---|---|---|
| All evaluated (v5) | 7,032 | 19.14% (1,346) | 3.20% (225) | 42.01% (2,954) | 9.06% (637) | 0.689 / 0.562 |
| 2023 Type o | 6,722 | 18.54% (1,246) | 2.32% (156) | 41.68% (2,802) | 7.97% (536) | 0.688 / 0.554 |
| 2023 Type m | 205 | 6.83% (14) | 7.32% (15) | 27.80% (57) | 18.05% (37) | 0.614 / 0.680 |
| 2023 Type g | 105 | 81.90% (86) | 51.43% (54) | 90.48% (95) | 60.95% (64) | 0.947 / 0.839 |
| **2024 Type o (likely bound OC)** | 5,619 | **20.48% (1,151)** | **2.33% (131)** | **42.57% (2,392)** | **7.81% (439)** | 0.692 / 0.554 |
| 2024 Type o, high-quality | 3,511 | 27.86% (978) | 2.68% (94) | 51.47% (1,807) | 8.09% (284) | 0.739 / 0.572 |
| 2024 Type m | 1,220 | 7.62% (93) | 2.13% (26) | 35.49% (433) | 8.93% (109) | 0.654 / 0.568 |
| 2023 o but not 2024 o | 1,151 | 8.51% (98) | 2.43% (28) | 36.58% (421) | 9.12% (105) | 0.660 / 0.565 |

- The pm advantage holds, and is slightly larger, on the open-cluster and likely-bound subsets.
- On the 2023 moving groups, pm does no better than counts at 1% (6.8% vs 7.3%), and its AUC is lower (0.61 vs 0.68).
- If thresholds are reset on each subset's own controls, the likely-bound subset gives 22.09% vs 2.71% at 1% and 42.78% vs 8.45% at 5%. See subset_recovery.csv.

Files: selection_by_type.csv, selection_by_type_slice.csv, crosstab_type2023_vs_type2024_evaluated.csv, cluster_eval_with_types.csv, subset_recovery.csv, selection_and_subsets.json.

## 3. Valid zero counts versus missing coverage
**What the grids contain.**
- counts_full.npy (PMBlur) and out_fullsky3\counts_grid.npy (BlurDiag) are identical.
- 2,326,425 patches have stars and 6,375 have count 0. None is negative, so no patch file is missing.
- The v5 paper agrees: 2,332,800 − 2,326,425 = 6,375 patches hold no stars.
- All 6,375 zero patches lie within about 6° of a celestial pole: 1,942 at dec −89.9° to −88.75°, and 4,433 at +83.75° to +89.9°.
- Spot check: D:\Gaia_Hsm\G3_36\X000\Y000\1_0.csv holds only the header, and a 1_0.npy empty marker sits beside it. These are valid zero counts.

**How the code treats them.**
- PMBlur (v5): valid = cnt > 0 in p2_worker, counts_z and stage_eval. Zero-count patches get zero weight in the smoothing, and z is set to NaN on them. So valid zeros are treated exactly like missing coverage.
  - The v5 paper (Section 3.1) states this openly: "Patches with no stars are given zero weight, and the smoothed counts are divided by the smoothed weights."
- The eval coverage fraction, frac_data, also counts only patches with stars.
- Blind peaks additionally require a full 5×5 neighbourhood of patches with stars.
- BlurDiag recount distinguishes −1 (missing file) from 0 (empty).
  - Its detection_maps smooths with valid = counts ≥ 0, so zeros count as valid. But it sets z to NaN wherever counts ≤ 0.
  - Its frac_data counts counts > 0.

**Uniform-density test.** The background is the expected count per patch for a uniform sky density, proportional to cos(dec), using the real v5 mask. The unchanged v5 Smoother and zmap were used. Results are in uniform_density_test.csv.
- Away from the poles (|dec| < 80°), the empirical z is essentially 0: median |z| < 1e-5. There is no systematic offset.
- The Poisson z carries a small curvature bias from using counts rather than density: about +0.086 at 20′ and +0.69 at 40′. The empirical normalisation removes it.
- Near the poles the excess (a − b)·n_eff becomes largely negative. For example, at 20′ the median excess is −112 at 85–86°, −1,358 at 86–87° and below −12,000 beyond 88°. It passes below the MIN_EXCESS = 6 requirement, so z becomes NaN:
  - 20′: no finite z beyond |dec| ≈ 86–87°.
  - 40′: no finite z beyond |dec| ≈ 85°.
  - 10′: finite only in places out to about 89°.
- The saved v5 maps show the same pattern (saved_maps_by_declination.csv). In counts_s0.333, 0 of the patches with stars have finite z beyond 87°. In counts_s0.667, none do beyond 85°, nor in the −85..−80° band.

**Cause.**
- Treating zero patches as valid (valid = cnt ≥ 0), or making every patch valid, reduces the negative polar excess but does not remove it. For example, at 20′ and 86–87° the median excess goes from −1,358 to −117.
- An exploratory variant that pads the declination smoothing across the pole, instead of the v5 mode="nearest", did not remove it either.
- The main cause is therefore geometric. Patch counts fall as cos(dec) toward the poles, while the detection statistic is computed on counts, not on surface density. Zero-count masking adds to the effect.
- polar_edge_and_mask_check.csv has the details. The padded variant is exploratory and was not validated against an analytic reference.

**Identical injections at several declinations.** Counts-only detection, empirical noise, on the uniform-density background and on the real counts. Six sites per declination, at least 60° apart in RA. Each site got a Gaussian source of 60 or 200 stars, with σ = 0.1° or 0.25°. Results are in injection_declination_summary.csv and injection_declination_sites.csv.
- Injecting the sites together gives the same result as injecting them one at a time. The difference is 0.000 except +0.043 at one 10′ polar site (injection_batching_check.csv).
- On the uniform background, the response is flat with declination from −85° to +85°. For 200 stars at σ = 0.1°, the median peak z is 2.57–2.59 at 10′, 1.54–1.60 at 20′ and 0.69–0.83 at 40′.
- At ±87°, only 10′ still gives a finite z (about 2.05–2.58), and 20′ and 40′ give none. At ±89°, no scale gives a finite z.
- On the real background, the response varies from site to site, as expected. It shows the same polar loss: nothing is finite at ±89°, and 20′ and 40′ are mostly missing at ±87°.
- The proper-motion cube was not re-binned, so the pm-sliced maps were not injection-tested. The saved pm maps keep finite values closer to the poles, because they store the maximum over bins.

**Effect on the v5 benchmark.** It is negligible. Only 10 evaluated clusters have |dec| > 80°, and 3 have |dec| > 85°. The polar loss matters for a blind search near the poles.

**Corrected configuration.** None was adopted, because the benchmark is unaffected. For later steps, the recommendation is:
- treat zero-count patches as valid zeros
- compute the statistic on surface density, counts divided by patch solid angle, or otherwise correct the cos(dec) trend
- flag or exclude |dec| > 85° for the larger scales

## 4. Where catalogue inputs are used
| Stage | Catalogue inputs used |
|---|---|
| PMBlur pass 1 (counts and pm cube) and pass 2 (z maps) | None. Candidate maps are built from Gaia stars only. |
| PMBlur eval, catalogue recovery | Position (ra, dec); parallax (slice); r50 (aperture radius min(max(r50, 10′), 0.6°), and scale choice); pmra/pmdec (pm-match tolerance, and exclusion outside the slice pm range); n and dist (table bins only). Controls reuse their cluster's slice, scale, aperture and pm. |
| PMBlur blind peaks | Peaks are generated without the catalogue. Matching afterwards uses catalogue position, r50 and pm. |
| BlurDiag clusters stage | Position and r50 (scale and aperture). |
| BlurDiag pm stage | Position, r50, and pm for known clusters. |
| HDBSCAN baseline (catalogue-recovery scoring) | Position, parallax slice, aperture and pm tolerance of each cluster and its controls. |

The catalogue inputs are confined to evaluation and matching, so candidate generation is already catalogue-free. The blind V6 search must keep it that way, including the per-cluster aperture, scale and pm tolerance.

## Blockers and caveats
- The Hunt & Reffert 2024 catalogue was not on disk, but the VizieR download worked, so there is no blocker for the likely-bound subset.
- The pm-sliced maps were not injection-tested, because that needs the pm cube to be re-binned. Only the saved pm maps were inspected.
- The cause of the polar anomaly is diagnosed but not fully separated. The edge-padding test was exploratory.
- One injection run was stopped and replaced by a batched version that gives identical results.
- The earlier attempt's two files, catalogue_selection.csv and controls_reconstructed.csv, were left unchanged.

## Files written
- STEP1_REPORT.md
- recomputed_eval_results.json, detections_fpr1.csv
- selection_by_type.csv, selection_by_type_slice.csv, crosstab_type2023_vs_type2024_evaluated.csv, cluster_eval_with_types.csv, subset_recovery.csv, selection_and_subsets.json
- hunt_reffert_2024_clusters.tsv
- uniform_density_test.csv, polar_edge_and_mask_check.csv, saved_maps_by_declination.csv
- injection_declination_sites.csv, injection_declination_summary.csv, injection_batching_check.csv
- scripts\*.py

