# GaiaBlur V7: fresh-field confirmation of the blind injection result

Prepared 23 Dec 2026, about 07:10 IST. Folder: F:\PaperSubmissions2026\GaiaBlur\V7_fresh_fields (copies in D:\PaperSubmissions2026\GaiaBlur\V7_fresh_fields and G:\PaperSubmissions2026\GaiaBlur\V7_fresh_fields).
The design was written to PREDECLARATION.md at 06:20:31 IST, before any new field was extracted (SHA256 93A4F6F4416F9CD4A550F4AF45BF0DDD791F36AA85EAE515C023134D160982AD). Himanshu approved the run at 06:17 IST and chose the primary rule: candidates that match known Hunt & Reffert (HR23) clusters are excluded from the inspection budget.
No existing file was modified, moved or deleted, and no manuscript was edited.

## 1. Answer
**Yes. At 1 candidate per deg^2 with known clusters excluded, GaiaBlur's advantage survives on the six fresh fields, and it is larger than in step 3.**
- Fresh fields, pooled: GaiaBlur recovered 69/144 injected groups (47.92%) and the HDBSCAN-based baseline recovered 48/144 (33.33%). The difference is **+14.58 pp**.
- Mean of the six field-level paired differences: +14.58 pp. Field bootstrap 95% interval [+6.94, +23.61]; paired t interval [+2.61, +26.56]. Both exclude zero.
- Secondary field-realization block interval: [+8.33, +20.83].
- **GaiaBlur is ahead in 6 of 6 fresh fields**, tied in 0 and behind in 0.
- For comparison, the same primary rule on the original six step 3 fields gives 55/144 vs 48/144, +4.86 pp, field bootstrap [-4.17, +17.36], t interval [-10.88, +20.61]. GaiaBlur was ahead in 2 fields, tied in 2 and behind in 2. This reproduces the step 3 post-analysis value of +4.86 pp.
- Secondary rule (known clusters counted), fresh fields at 1 per deg^2: 69/144 vs 47/144, +15.28 pp, field bootstrap [+7.64, +23.61], ahead in 6 of 6 fields.
- All twelve held-out fields together (secondary check), primary rule at 1 per deg^2: 124/288 vs 96/288, +9.72 pp, field bootstrap [+2.78, +17.36], t interval [+1.03, +18.42]. GaiaBlur was ahead in 8 fields, tied in 2 and behind in 2.

**The crowded-plane failure repeats.** On the full lists in the two new plane fields, with known clusters excluded, GaiaBlur recovered 9/48 injections (NEW_PLANE_1 4/24, NEW_PLANE_2 5/24) and HDBSCAN recovered 31/48 (13/24 and 18/24). GaiaBlur recovered fewer than half as many, which is the predeclared criterion. With known clusters counted the counts are 9/48 vs 33/48. In step 3 the plane full lists gave 6/48 vs 34/48. As in step 3, the failure shows at higher workload: at 5 per deg^2 (primary rule) the new plane fields give GaiaBlur 4 vs 8 and 5 vs 9. At 1 per deg^2, though, GaiaBlur was slightly ahead in both new plane fields (4 vs 2 and 4 vs 3).

## 2. Fields
| id | regime | l | b | RA | Dec | core stars (G<19, plx>=0.10) | HR23 within 1.5 deg | nearest step 3 field (sep.) | nearest new field (sep.) |
|---|---|---|---|---|---|---|---|---|---|
| NEW_PLANE_1 | crowded plane | 310.0 | 0.0 | 208.072 | -62.034 | 213,731 | 28 | TEST_PLANE_1 (20.00 deg) | NEW_PLANE_2 (40.00 deg) |
| NEW_PLANE_2 | crowded plane | 350.0 | 0.0 | 259.873 | -37.315 | 134,422 | 18 | TEST_PLANE_2 (20.00 deg) | NEW_EXTINCT_2 (17.25 deg) |
| NEW_EXTINCT_1 | patchy extinction | 174.0 | -14.0 | 69.691 | 25.616 | 10,951 | 0 | TEST_EXTINCT_2 (31.91 deg) | NEW_LOWDENS_1 (44.38 deg) |
| NEW_EXTINCT_2 | patchy extinction | 353.0 | +17.0 | 246.486 | -24.392 | 14,267 | 1 | TEST_PLANE_2 (28.32 deg) | NEW_PLANE_2 (17.25 deg) |
| NEW_LOWDENS_1 | lower density | 180.0 | +30.0 | 120.441 | 40.316 | 9,303 | 0 | CAL_LOWDENS (28.86 deg) | NEW_EXTINCT_1 (44.38 deg) |
| NEW_LOWDENS_2 | lower density | 270.0 | -30.0 | 89.299 | -61.033 | 15,150 | 0 | TEST_LOWDENS_1 (28.86 deg) | NEW_PLANE_1 (48.44 deg) |

No cutout overlaps a step 3 cutout or another new cutout (overlap would need a separation below 7.1 deg). No field was replaced. The median local background within 0.25 deg in the injected group's slice is 2,835 stars in NEW_PLANE_1 and 1,055 in NEW_PLANE_2, against 123 to 217 in the other four new fields. Manifest: fresh_field_manifest.csv/.json.

Field character, noted after extraction: the four new non-plane fields are sparse. NEW_EXTINCT_2 (rho Ophiuchi) has 14,267 core stars, against 46,975 for the step 3 Cepheus extinction field TEST_EXTINCT_1. NEW_LOWDENS_1 has 9,303, against about 23,000 to 25,000 for the step 3 lower-density fields. This may contribute to the larger advantage on the fresh fields, but that was not tested.

## 3. Methods, injections and matching (unchanged from step 3)
- Frozen settings: GaiaBlur gb_exc4_bg3 (min_exc 4.0, bg_factor 3.0, z_floor 2.0); HDBSCAN hdb_m8_rob_cst (mcs 8, ms 8, robust scaling, pm_cst score, cap 35,000). Nothing was tuned.
- The detection, merging, injection and matching functions were imported unchanged from V6_step3_blind\scripts\step3_blind_eval.py.
- Injections: the step 3 generator and grid, 6 realizations x 4 groups per field, 144 injections. As in step 3, 108 are interior and 36 sit on bin boundaries (12 at parallax 0.33, 12 at parallax 1.00, 12 on a PM-bin edge).
- Workload: k = round(W x 4) merged candidates per realization in the 4 deg^2 core, ranked by each method's own score.

## 4. Fresh fields: recall versus workload
Primary rule, known clusters excluded before the top-N cut:

| W (/deg^2) | GaiaBlur | HDBSCAN | GB - HDB (pp) | field bootstrap 95% | field t 95% | realization-block 95% (secondary) | fields ahead / tied / behind |
|---|---|---|---|---|---|---|---|
| 0.5 | 51/144 (35.42%) | 28/144 (19.44%) | +15.97 | [+8.33, +24.31] | [+4.43, +27.51] | [+11.11, +21.53] | 5 / 1 / 0 |
| **1.0 (primary)** | **69/144 (47.92%)** | **48/144 (33.33%)** | **+14.58** | **[+6.94, +23.61]** | **[+2.61, +26.56]** | [+8.33, +20.83] | **6 / 0 / 0** |
| 2.0 | 78/144 (54.17%) | 74/144 (51.39%) | +2.78 | [-3.47, +9.72] | [-6.67, +12.22] | [-4.86, +10.42] | 3 / 1 / 2 |
| 3.0 | 80/144 (55.56%) | 87/144 (60.42%) | -4.86 | [-12.50, +2.08] | [-15.72, +6.00] | [-11.11, +1.39] | 3 / 0 / 3 |
| 5.0 | 85/144 (59.03%) | 102/144 (70.83%) | -11.81 | [-18.75, -4.86] | [-21.55, -2.06] | [-18.75, -4.86] | 0 / 1 / 5 |
| full lists | 86/144 (59.72%) | 117/144 (81.25%) | -21.53 | [-37.50, -7.64] | [-43.02, -0.03] | [-30.56, -12.48] | 0 / 0 / 6 |

Secondary rule, known clusters counted:

| W (/deg^2) | GaiaBlur | HDBSCAN | GB - HDB (pp) | field bootstrap 95% | field t 95% | fields ahead / tied / behind |
|---|---|---|---|---|---|---|
| 0.5 | 51/144 | 26/144 | +17.36 | [+11.81, +24.31] | [+8.02, +26.71] | 6 / 0 / 0 |
| 1.0 | 69/144 | 47/144 | +15.28 | [+7.64, +23.61] | [+3.65, +26.90] | 6 / 0 / 0 |
| 2.0 | 78/144 | 72/144 | +4.17 | [-0.69, +9.72] | [-3.66, +11.99] | 3 / 2 / 1 |
| 3.0 | 80/144 | 85/144 | -3.47 | [-10.42, +2.08] | [-12.82, +5.87] | 3 / 0 / 3 |
| 5.0 | 85/144 | 102/144 | -11.81 | [-19.44, -4.17] | [-23.01, -0.60] | 0 / 1 / 5 |
| full lists | 86/144 | 119/144 | -22.92 | [-38.89, -7.64] | [-46.01, +0.18] | 0 / 0 / 6 |

The pattern matches step 3. GaiaBlur leads at low workload, the methods are level near 2 per deg^2, and HDBSCAN leads at 3 per deg^2 and above and on the full lists. On the fresh fields the two rules give nearly the same result, because the new non-plane fields contain almost no HR23 clusters (section 7).
Figure: fig_fresh_recall_vs_workload.png. Table: summary_recall_by_workload.csv.

## 5. Per-field paired differences at 1 candidate per deg^2
Counts are recovered injections out of 24.

| field set | rule | field | regime | GaiaBlur | HDBSCAN | GB - HDB (pp) |
|---|---|---|---|---|---|---|
| fresh | excl_known (primary) | NEW_PLANE_1 | crowded plane | 4 | 2 | +8.33 |
| fresh | excl_known (primary) | NEW_PLANE_2 | crowded plane | 4 | 3 | +4.17 |
| fresh | excl_known (primary) | NEW_EXTINCT_1 | patchy extinction | 12 | 11 | +4.17 |
| fresh | excl_known (primary) | NEW_EXTINCT_2 | patchy extinction | 12 | 7 | +20.83 |
| fresh | excl_known (primary) | NEW_LOWDENS_1 | lower density | 15 | 11 | +16.67 |
| fresh | excl_known (primary) | NEW_LOWDENS_2 | lower density | 22 | 14 | +33.33 |
| step 3 | excl_known (primary) | TEST_PLANE_1 | crowded plane | 2 | 4 | -8.33 |
| step 3 | excl_known (primary) | TEST_PLANE_2 | crowded plane | 3 | 4 | -4.17 |
| step 3 | excl_known (primary) | TEST_EXTINCT_1 | patchy extinction | 6 | 6 | 0.00 |
| step 3 | excl_known (primary) | TEST_EXTINCT_2 | patchy extinction | 13 | 13 | 0.00 |
| step 3 | excl_known (primary) | TEST_LOWDENS_1 | lower density | 14 | 12 | +8.33 |
| step 3 | excl_known (primary) | TEST_LOWDENS_2 | lower density | 17 | 9 | +33.33 |

Under the secondary rule on the fresh fields, the per-field counts at 1 per deg^2 are the same except NEW_PLANE_1, where HDBSCAN drops from 2 to 1 (+12.50 pp). Under the secondary rule on the step 3 fields, the counts are TEST_PLANE_1 2 vs 2, TEST_PLANE_2 3 vs 3, TEST_EXTINCT_1 6 vs 2, TEST_EXTINCT_2 13 vs 12, TEST_LOWDENS_1 14 vs 12 and TEST_LOWDENS_2 17 vs 9. This shows that in step 3 the known-cluster exclusion mainly helped HDBSCAN in TEST_EXTINCT_1, which has 16 HR23 clusters within 1.5 deg.
Figure: fig_fresh_per_field_diff_w1.png. Table: summary_per_field.csv (all operating points and both rules).

## 6. Original step 3 fields, primary rule, all operating points
| W (/deg^2) | GaiaBlur | HDBSCAN | GB - HDB (pp) | field bootstrap 95% | field t 95% | fields ahead / tied / behind |
|---|---|---|---|---|---|---|
| 0.5 | 41/144 | 27/144 | +9.72 | [+2.08, +20.14] | [-3.44, +22.89] | 4 / 2 / 0 |
| 1.0 | 55/144 | 48/144 | +4.86 | [-4.17, +17.36] | [-10.88, +20.61] | 2 / 2 / 2 |
| 2.0 | 63/144 | 73/144 | -6.94 | [-16.67, +3.47] | [-20.96, +7.07] | 2 / 0 / 4 |
| 3.0 | 65/144 | 83/144 | -12.50 | [-23.61, -0.69] | [-29.09, +4.09] | 1 / 1 / 4 |
| 5.0 | 69/144 | 99/144 | -20.83 | [-34.03, -6.25] | [-41.34, -0.32] | 1 / 0 / 5 |
| full lists | 72/144 | 109/144 | -25.69 | [-42.36, -9.03] | [-50.03, -1.36] | 1 / 0 / 5 |

The twelve-field combined table is in summary_combined_12_fields.csv.

## 7. Review item 2 checks
**Was the workload actually matched?** Yes, at every operating point up to 5 per deg^2 on the fresh fields, under both rules and for both methods.
- Fresh fields: at W = 0.5, 1, 2, 3 and 5, every one of the 36 realizations had exactly k = 2, 4, 8, 12 and 20 candidates inspected, for both methods and both rules. **0 realizations fell short.**
- Step 3 fields: no shortfall at W = 0.5, 1, 2 or 3. At W = 5, GaiaBlur fell short in 7 of 36 realizations under the primary rule (TEST_EXTINCT_1 R2, R3, R4 and TEST_EXTINCT_2 R0, R1, R2, R4, with 15 to 19 candidates available instead of 20) and in 4 of 36 under the secondary rule (TEST_EXTINCT_2 R0, R1, R2, R4). HDBSCAN never fell short. So at 5 per deg^2 in step 3, GaiaBlur's workload was slightly below the budget in those realizations. The primary operating point, 1 per deg^2, is not affected.
- Full lists, fresh injected runs: GaiaBlur produced 1,028 merged candidates (7.14 per deg^2), 13 of them known; HDBSCAN produced 2,206 (15.32 per deg^2), 171 of them known. After excluding known clusters, the lists hold 1,015 and 2,035 candidates, on average 28.19 and 56.53 per realization.
- Tables: summary_inspected_and_shortfalls.csv and inspected_per_realization.csv.

**Matching tolerances (from the step 3 code, unchanged):**
- Position: separation <= min(max(2 r50, 0.25 deg), 0.50 deg) from the injected centre.
- Proper motion: |dpmra| <= tol and |dpmdec| <= tol, with tol = max(1.5 PM-bin widths, 1.0 mas/yr). The PM-bin width is 2h/32, where h is the slice PM half-range (8, 12 or 24 mas/yr), so tol = 1.0, 1.125 and 2.25 mas/yr in the far, mid and near slices.
- Parallax: the candidate's slice equals the group's slice, or |dplx| <= 0.25 max(plx, 0.20).
- Known-cluster label: the same tolerances against each HR23 cluster within 1.5 deg of the field centre, using the cluster's r50, PM and parallax. The first matching cluster in catalogue order is recorded.

**One-to-one assignment:** candidates are taken in descending score order (the merged list order). Each candidate is assigned to the nearest injected group that it matches and that is not yet assigned; each group gets at most one candidate. Extra candidates that match an already assigned group are duplicates. An injection counts as recovered at a workload if its assigned candidate is among the inspected candidates.

**Pre-match rate** (original, uninjected field candidates tested against each realization's injection locations with the injection tolerances):
- Fresh fields, GaiaBlur: 1 of 1,092 candidate-realization pairs pre-matched (0.09%). One injected group of 144 (NEW_EXTINCT_1) had a pre-matching original GaiaBlur candidate.
- Fresh fields, HDBSCAN: 11 of 2,130 pairs (0.52%). 9 injected groups of 144 had a pre-matching original HDBSCAN candidate: 7 in NEW_PLANE_1 (29.17%), 1 in NEW_PLANE_2 and 1 in NEW_LOWDENS_1.
- Step 3 fields, GaiaBlur: 0 of 1,098 pairs; 0 of 144 injections.
- Step 3 fields, HDBSCAN: 29 of 2,418 pairs (1.20%); 21 of 144 injections (7 in each plane field, 2, 1, 2 and 2 in the others).
- Persistence check: most candidates in the injected runs lie within 0.1 deg and the PM tolerance of an original-field candidate of the same method. On the fresh fields this is 82% to 98% for GaiaBlur and 53% to 75% for HDBSCAN. But the candidates assigned to injections almost never do: 0 of 86 for GaiaBlur on the fresh fields, and 4 of 119 for HDBSCAN (all in the plane fields).
- So chance coincidences between background candidates and injection locations are rare, and they occur mainly for HDBSCAN in the crowded plane. They cannot explain GaiaBlur's low-workload advantage.
- Tables: prematch_by_field.csv, prematch_injections_by_field.csv, prematch_per_injection.csv.

**Known clusters that are also injections:** in the fresh injected runs, 0 GaiaBlur candidates and 2 HDBSCAN candidates were labelled both as a known cluster and as an assigned injection. In step 3 the counts were 0 and 5.

## 8. Runtime
On the 36 fresh injected runs, mean time per run was 5.42 s for GaiaBlur and 27.07 s for HDBSCAN, a ratio of 5.0. By regime, GaiaBlur took 6.20 s and HDBSCAN 75.71 s in the crowded plane; 5.01 s and 3.12 s in patchy extinction; and 5.04 s and 2.37 s in lower density. As the review noted, the average speedup comes from the plane fields; HDBSCAN is faster in the other new fields. HDBSCAN subsampled tiles in the plane fields (6 tile/slice combinations per run in NEW_PLANE_1, 4 in NEW_PLANE_2).
Wall-clock time: field extraction 980 s, evaluation 1,369 s.

## 9. Deviations from the predeclaration
- None in the design. The six predeclared fields were used unchanged, with the frozen settings, the step 3 injection grid, the primary rule and the primary operating point.
- Additions not listed in the plan: a two-sided sign test on the six fresh field differences at W = 1 (6 of 6 positive, p = 0.03125) is recorded in logs\fresh_combined.log only. It was not predeclared and is not used above.
- The tie-break for candidates with equal scores follows the saved rank order. The step 3 primary-rule numbers are reproduced exactly (55 vs 48 at 1 per deg^2 with known clusters excluded; 55 vs 40 with them counted).

## 10. Caveats
- Six fresh fields, 24 injections each. The field-level intervals are wide, although both exclude zero at the primary operating point.
- The baseline is the same HDBSCAN-based baseline as step 3, not a published pipeline.
- The synthetic groups are Plummer profiles with simple error models.
- The fresh non-plane fields are sparser than the step 3 ones (section 2).

## 11. Files
- PREDECLARATION.md
- FRESH_FIELDS_REPORT.md (this file)
- fresh_field_manifest.csv, fresh_field_manifest.json
- fresh_injection_manifest.csv, fresh_per_injection_results.csv, fresh_per_candidate_results.csv, fresh_original_fields_summary.csv, fresh_runtime_memory_summary.csv
- per_injection_detection_flags.csv (detection flags for both field sets, both rules and all operating points)
- summary_recall_by_workload.csv, summary_per_field.csv, summary_combined_12_fields.csv, summary_inspected_and_shortfalls.csv, inspected_per_realization.csv
- prematch_by_field.csv, prematch_injections_by_field.csv, prematch_per_injection.csv
- fig_fresh_recall_vs_workload.png, fig_fresh_per_field_diff_w1.png
- fields_cache\*.npz (six new field cutouts)
- scripts\fresh_prep_fields.py, fresh_blind_eval.py, fresh_analysis.py, fresh_combined.py, fresh_figures.py, sep_check.py, sep_check2.py
- logs\ (run logs and baseline_hashes_before.tsv, the SHA256 list of all pre-existing files in the GaiaBlur folder)

Commands, run from this folder with Python 3.12: python scripts\fresh_prep_fields.py; python scripts\fresh_blind_eval.py; python scripts\fresh_analysis.py; python scripts\fresh_combined.py; python scripts\fresh_figures.py.
