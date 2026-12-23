# GaiaBlur V6 — Step 3: Blind injection comparison on real Gaia backgrounds

Prepared 23 Dec 2026, about 01:12 IST. Brief: ClaudeToDoV6.docx, section 3.
Folder: F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind. All v5, Step 1 and Step 2 files were left read-only, and nothing was deleted.

## 0. Status
The full blind evaluation (\`scripts\step3_blind_eval.py\`, PID 11984) finished normally at 01:08:30 IST with no errors (\`step3_blind_eval.err\` is empty). It ran all 9 original fields and all 144 held-out injections (6 fields × 6 realizations × 4 groups). The post-analysis in this report recomputes the matched-workload comparison from the per-candidate table. It adds per-field workload matching, extra breakdowns, and the known-system check. It writes only new files, whose names end in \`_post\`.

## 1. Design
- **Fields.** There are 9 predeclared fields (\`field_manifest.csv/.json\`, cached in \`fields_cache\`). Each field is a 5° × 5° cutout with a 2° × 2° search core (4.0 deg²).
  - Pilot/calibration fields: CAL_PLANE (l=30, b=0, crowded plane), CAL_EXTINCT (Cygnus X, patchy extinction), CAL_LOWDENS (l=150, b=+20).
  - Held-out fields: TEST_PLANE_1 (Carina), TEST_PLANE_2 (Norma/Centaurus), TEST_EXTINCT_1 (Cepheus/Cassiopeia), TEST_EXTINCT_2 (Orion B), TEST_LOWDENS_1 (Puppis/CMa), TEST_LOWDENS_2 (Hercules).
  - Stars: Gaia DR3 with G < 19 and parallax ≥ 0.10 mas, from D:\Gaia_Hsm\G3_36.
- **Injections.** Synthetic co-moving groups were added to copies of the real fields.
  - Observable members after cuts: 15, 25, 50 or 100.
  - Plummer half-member radius r50: 0.08°, 0.15° or 0.30°.
  - Proper-motion contrast: 0.5σ (low), 1.5σ (medium) or 3.0σ (high), where σ is the robust PM dispersion of the local field in that parallax slice.
  - Parallax slices: far (0.22 mas), mid (0.60) or near (1.80).
  - Magnitude distribution: 12.5–18.9. Magnitude-dependent Gaia astrometric errors were added, plus internal spreads of 0.08·plx in PM and 0.02·plx in parallax.
  - Bin-boundary injections: 36 of the 144 held-out injections sit on a bin boundary. 12 are on the parallax boundary at 0.33 mas, 12 on the parallax boundary at 1.00 mas, and 12 on a PM-bin edge. The other 108 are interior.
  - Runs on the original, uninjected fields are in Part A.
  - Manifest: \`injection_manifest.csv\`.
- **Tuning and freezing.** Both methods were tuned on the 3 calibration fields only (48 pilot injections; \`pilot_tuning_results.json\`).
  - Frozen GaiaBlur: gb_exc4_bg3 (min_exc 4.0, background factor 3.0, z_floor 2.0).
  - Frozen HDBSCAN: hdb_m8_rob_cst (min_cluster_size 8, min_samples 8, robust scaling, pm_cst score).
  - The v5 GaiaBlur settings (gb_exc6_bg5) were also run as a reference.
  - No setting was changed after the held-out runs.
- **Blind search.** Candidate generation uses only the stars in the field. No catalogue positions, radii or catalogue astrometry enter it. Hunt & Reffert (2023) clusters are used only afterwards, to label candidates.
- **Matching tolerances, fixed in the code before evaluation.**
  - Position: within min(max(2·r50, 0.25°), 0.50°) of the injected centre.
  - Proper motion: |Δpmra| and |Δpmdec| ≤ max(1.5 PM-bin widths, 1.0 mas/yr).
  - Parallax: same parallax slice, or |Δplx| ≤ 0.25·max(plx, 0.20).
  - Each injected group is matched to at most one candidate, assigned greedily in score order. Extra matching candidates are counted as duplicates.
- **Duplicate merging.** Candidates within 0.25° whose PM agrees within the PM tolerance are merged, keeping the highest score. Workload is counted after merging, over the 4 deg² core.

## 2. Baseline documentation (HDBSCAN-based baseline)
This is an HDBSCAN-based baseline. It does not reproduce any identified published pipeline.
- **Features:** (x, y, pmra, pmdec, parallax) in the tangent plane.
- **Scaling:** robust, (value − median)/(IQR/1.349), computed per slice and tile. A standard-scaling variant was tried in the pilot.
- **Field boundaries:** the 5° × 5° cutout is split by the same three parallax slices as GaiaBlur (far 0.10–0.33, mid 0.33–1.00, near ≥ 1.00 mas). Stars are also limited to the slice PM box (±8, ±12, ±24 mas/yr). Each slice is searched in 4 overlapping tiles of half-width 0.8°, centred at (±0.5°, ±0.5°).
- **Clustering:** sklearn HDBSCAN, cluster_selection_method = "leaf", n_jobs = 4.
- **Crowded tiles:** a tile with more than 35,000 stars is randomly subsampled to 35,000 (seed 101). This happened on all 8 tile/slice combinations in TEST_PLANE_1 and on 6 in TEST_PLANE_2.
- **Candidate:** a cluster whose median position lies inside the core.
- **Score (pm_cst):** a PM-filtered spatial contrast significance. It counts stars near the cluster PM within r_cl (the 75th-percentile radius), minus the background expected from the annulus r_cl to 3·r_cl, divided by sqrt(expected). A probability-sum score was tried in the pilot and did worse at low workload.
- **Duplicate merging:** the same rule as for GaiaBlur, applied across tiles and slices.
- **Pilot tuning at 2 candidates/deg² (48 pilot injections):**
  - hdb_m8_rob_cst: 41.67% (20/48)
  - hdb_m10_rob_cst: 33.33% (16/48)
  - hdb_m10_std_cst: 37.50% (18/48)
  - hdb_m10_rob_prob: 27.08% (13/48)
- **Pilot tuning of GaiaBlur at 2 candidates/deg²:**
  - gb_exc4_bg3: 52.08% (25/48)
  - gb_exc6_bg5: 39.58% (19/48)
  - gb_exc4_bg5: 35.42% (17/48)

## 3. Why raw recovery counts are not comparable
At the frozen generation settings, on the 36 held-out injected runs:
- GaiaBlur produced 1,014 merged candidates, 7.04 per deg².
- HDBSCAN produced 2,447 merged candidates, 16.99 per deg².

Counting every match in those lists, with no workload limit:
- GaiaBlur recovered 72/144 injections (50.0%).
- HDBSCAN recovered 114/144 (79.2%).

Of the HDBSCAN candidates, 299 matched known HR23 systems and 2,039 were neither injected nor known. For GaiaBlur the figures are 36 and 906. The lists therefore differ in size by a factor of about 2.4, so the comparison below is made at matched candidate workload.

## 4. How the workload was matched
Workload W is the number of merged candidates per deg² that an observer would inspect.
- **Primary rule, per-realization top-N.** In each field realization, the candidates of each method are ranked by that method's own score. The top k = round(W × 4) are kept. Every field and every realization then gets exactly the same inspection budget for both methods, and the rule does not assume that scores can be compared across fields.
- **Sensitivity rule 1, global score threshold (the rule used by step3_blind_eval.py and the pilot).** One score threshold per method is chosen so that the pooled candidate count over all 36 runs equals W × 144 deg². This lets the budget move between fields toward the fields with higher scores.
- **Sensitivity rule 2, per-field threshold.** As rule 1, but with a separate threshold for each field.
- **Sensitivity rule 3, per-realization top-N excluding known systems.** Candidates matched to known HR23 clusters are removed before taking the top k, and workload counts only the remaining candidates. This treats known clusters as already catalogued rather than as inspection cost.
- **GaiaBlur list limit.** The frozen GaiaBlur list holds at most about 7.0 candidates/deg² on average (4.5–8.4 by field). Above that, GaiaBlur cannot reach the target workload, so points at W ≥ 7.5 compare unequal workloads. They are shown only for completeness.
- **Paired uncertainties.** Differences are paired by injection. Bootstrap 95% CIs are given for three resampling units: injections, field × realization blocks (36 blocks), and fields (6 fields, a coarse cluster bootstrap).

## 5. Primary comparison: held-out injection recall at matched workload (144 injections)
Per-realization top-N (primary):

| W (/deg²) | GaiaBlur | HDBSCAN | GB − HDB (pp) | 95% CI, realization blocks | 95% CI, fields | GB only / HDB only |
|---|---|---|---|---|---|---|
| 0.25 | 15.28% (22/144) | 8.33% (12/144) | +6.94 | [+3.47, +10.42] | [+2.08, +11.81] | 16 / 6 |
| 0.5 | 25.69% (37/144) | 14.58% (21/144) | +11.11 | [+5.56, +16.67] | [+4.86, +20.14] | 18 / 2 |
| 1.0 | 38.19% (55/144) | 27.78% (40/144) | +10.42 | [+4.86, +16.67] | [+2.08, +20.83] | 19 / 4 |
| 1.5 | 40.97% (59/144) | 36.81% (53/144) | +4.17 | [−0.69, +9.03] | [0.00, +9.72] | 14 / 8 |
| 2.0 | 43.75% (63/144) | 43.06% (62/144) | +0.69 | [−3.47, +4.86] | [−3.47, +6.25] | 9 / 8 |
| 3.0 | 44.44% (64/144) | 52.08% (75/144) | −7.64 | [−13.89, −1.39] | [−15.97, +2.08] | 9 / 20 |
| 4.0 | 46.53% (67/144) | 56.94% (82/144) | −10.42 | [−18.06, −2.78] | [−19.44, +1.39] | 8 / 23 |
| 5.0 | 47.22% (68/144) | 65.28% (94/144) | −18.06 | [−25.69, −10.42] | [−29.86, −5.56] | 6 / 32 |
| 7.5* | 49.31% (71/144) | 72.92% (105/144) | −23.61 | | | 6 / 40 |
| full lists* | 50.00% (72/144) at 7.04/deg² | 79.17% (114/144) at 16.99/deg² | −29.17 | | | 6 / 48 |

\* Not matched: the GaiaBlur list is exhausted.

Global-threshold rule (eval script), for sensitivity:

| W | GaiaBlur | HDBSCAN | GB − HDB (pp) | field CI |
|---|---|---|---|---|
| 0.5 | 29.17% (42/144) | 10.42% (15/144) | +18.75 | [+6.94, +31.94] |
| 1.0 | 40.97% (59/144) | 23.61% (34/144) | +17.36 | [+2.08, +34.03] |
| 2.0 | 43.06% (62/144) | 40.97% (59/144) | +2.08 | [−11.81, +18.75] |
| 5.0 | 46.53% (67/144) | 64.58% (93/144) | −18.06 | [−35.42, +0.69] |
| 10.0* | 50.00% (72/144) | 77.08% (111/144) | −27.08 | [−44.44, −9.72] |

The v5 GaiaBlur settings under the global rule give 29.86%, 40.97%, 43.75%, 45.83% and 47.22% at W = 0.5, 1, 2, 5 and 10. That is close to the tuned settings.

Other rules, GB − HDB in pp:

| Rule | W=1 | W=2 | W=5 |
|---|---|---|---|
| Per-field threshold | +15.28 (58 vs 36) | 0.00 (62 vs 62) | −15.97 (69 vs 92) |
| Top-N excluding known systems | +4.86 (55 vs 48) | −6.94 (63 vs 73) | −20.83 (69 vs 99) |

**Reading.**
- At low workload (W ≤ 1 per deg²), GaiaBlur recovers more injections than the HDBSCAN baseline. The advantage is +7 to +11 pp under the primary rule and up to +19 pp under the global rule.
- At about 2 per deg² the two methods are equal.
- At 3 per deg² and above, HDBSCAN recovers more, by 8–18 pp at W = 3–5, and the gap widens as the workload grows.
- If known clusters are not counted as inspection cost, the low-workload GaiaBlur advantage shrinks to +4.9 pp at W = 1 (CI includes 0). HDBSCAN is already ahead at W = 2.
- Figure: \`fig_step3_recall_vs_workload.png\`. Tables: \`step3_curves_by_rule_post.csv\`, \`heldout_recall_workload_curve.csv\`.

## 6. Does the result persist across independent fields? (primary rule, counts out of 24)
| Field | Type | W=1 GB | W=1 HDB | W=2 GB | W=2 HDB | W=5 GB | W=5 HDB | Full list GB | Full list HDB |
|---|---|---|---|---|---|---|---|---|---|
| TEST_PLANE_1 | crowded plane | 2 | 2 | 2 | 3 | 2 | 9 | 2 | 17 |
| TEST_PLANE_2 | crowded plane | 3 | 3 | 3 | 3 | 3 | 9 | 4 | 17 |
| TEST_EXTINCT_1 | patchy extinction | 6 | 2 | 6 | 7 | 7 | 16 | 8 | 17 |
| TEST_EXTINCT_2 | patchy extinction | 13 | 12 | 15 | 16 | 17 | 22 | 18 | 22 |
| TEST_LOWDENS_1 | lower density | 14 | 12 | 17 | 16 | 18 | 19 | 18 | 20 |
| TEST_LOWDENS_2 | lower density | 17 | 9 | 20 | 17 | 21 | 19 | 22 | 21 |

- **W = 1.** GaiaBlur is ahead in 4 of 6 fields and tied in the 2 crowded-plane fields.
- **W = 2.** GaiaBlur is ahead in 2 fields, tied in 1 and behind in 3.
- **W = 5.** GaiaBlur is ahead only in TEST_LOWDENS_2 (21 vs 19).
- **Full lists.** HDBSCAN recovers far more in the crowded plane (17/24 vs 2–4/24 in each plane field).

## 7. Breakdowns (primary rule; counts; \`step3_breakdowns_post.csv\`, \`fig_step3_breakdowns.png\`)
| Breakdown | Group (n) | W=1 GB | W=1 HDB | W=2 GB | W=2 HDB | W=5 GB | W=5 HDB | Full list GB | Full list HDB |
|---|---|---|---|---|---|---|---|---|---|
| Field type | crowded plane (48) | 5 | 5 | 5 | 6 | 5 | 18 | 6 | 34 |
| | patchy extinction (48) | 19 | 14 | 21 | 23 | 24 | 38 | 26 | 39 |
| | lower density (48) | 31 | 21 | 37 | 33 | 39 | 38 | 40 | 41 |
| Members | 15 (36) | 1 | 1 | 6 | 4 | 8 | 9 | 11 | 17 |
| | 25 (36) | 11 | 3 | 13 | 10 | 15 | 24 | 16 | 26 |
| | 50 (36) | 20 | 18 | 21 | 24 | 22 | 28 | 22 | 36 |
| | 100 (36) | 23 | 18 | 23 | 24 | 23 | 33 | 23 | 35 |
| r50 | 0.08° (48) | 14 | 14 | 15 | 19 | 18 | 34 | 18 | 41 |
| | 0.15° (48) | 20 | 12 | 22 | 21 | 23 | 32 | 25 | 40 |
| | 0.30° (48) | 21 | 14 | 26 | 22 | 27 | 28 | 29 | 33 |
| PM contrast | low 0.5σ (48) | 14 | 14 | 15 | 19 | 18 | 34 | 18 | 41 |
| | medium 1.5σ (48) | 20 | 12 | 22 | 21 | 23 | 32 | 25 | 40 |
| | high 3.0σ (48) | 21 | 14 | 26 | 22 | 27 | 28 | 29 | 33 |
| Bin placement | interior (108) | 45 | 32 | 51 | 48 | 53 | 74 | 55 | 88 |
| | parallax boundary 0.33 (12) | 2 | 0 | 4 | 3 | 5 | 4 | 5 | 7 |
| | parallax boundary 1.00 (12) | 4 | 5 | 4 | 7 | 5 | 10 | 5 | 12 |
| | PM-bin boundary (12) | 4 | 3 | 4 | 4 | 5 | 6 | 7 | 7 |
| Slice | far (54) | 14 | 8 | 17 | 16 | 20 | 28 | 23 | 37 |
| | mid (54) | 19 | 14 | 24 | 21 | 25 | 33 | 26 | 42 |
| | near (36) | 22 | 18 | 22 | 25 | 23 | 33 | 23 | 35 |

- **Lower-density fields** are the regime where GaiaBlur is at least comparable at every workload. It leads at W = 1 (31/48 vs 21/48) and is level at W = 5 (39 vs 38) and on the full lists (40 vs 41).
- **Crowded plane.** GaiaBlur recovers only 6/48 injections even with its full list, against 34/48 for HDBSCAN. The median local background within 0.25° in the group's slice is 6,017 stars in the plane, against about 350 in the other two field types.
- **Compact or low-contrast groups** (r50 = 0.08°, or low PM contrast) are where HDBSCAN gains most at higher workload: 34/48 vs 18/48 at W = 5.
- **Extended, high-contrast groups** (r50 = 0.30°, or high contrast) are where GaiaBlur holds its own: 27/48 vs 28/48 at W = 5.
- **Bin boundaries.** The boundary samples are small (n = 12 each). PM-boundary injections show no GaiaBlur penalty (full list 7/12 for both methods). Parallax-boundary injections at 1.00 mas favour HDBSCAN at higher workload. Treat these as descriptive only.
- **Caution on confounding.** Contrast and r50 are partly correlated by the stratified design. For example, the high-contrast set overlaps the r50 = 0.30° set.

## 8. Inspection of GaiaBlur-only and HDBSCAN-only recoveries (\`step3_discordant_recoveries_post.csv\`)
**At W = 2 (primary rule): 9 GaiaBlur-only, 8 HDBSCAN-only.**
- **GaiaBlur-only.**
  - 7 of 9 are in lower-density fields, and 2 are in TEST_EXTINCT_2.
  - 6 of 9 have r50 = 0.30°, and 6 of 9 have high contrast.
  - 4 of 9 have only 15 members.
  - 3 were never found by HDBSCAN: TEST_LOWDENS_1_R1_G0, TEST_LOWDENS_2_R4_G0 and TEST_LOWDENS_2_R5_G1. All three have 15–25 members, r50 = 0.30° and high contrast. The other 6 were found by HDBSCAN but ranked below its top 8.
  - This fits GaiaBlur's kernel smoothing favouring extended, diffuse groups.
- **HDBSCAN-only.**
  - 5 of 8 are compact (r50 = 0.08°), and 5 of 8 have low contrast.
  - 7 of 8 were never generated by GaiaBlur; they are absent from its full list, not just ranked low.
  - The compact, low-contrast groups are the clearest HDBSCAN advantage.

**At W = 5 (primary rule): 6 GaiaBlur-only, 32 HDBSCAN-only.**
- **GaiaBlur-only.** All 6 are in lower-density fields, and 5 of 6 have 15 members.
- **HDBSCAN-only.**
  - 13 are in the crowded plane and 14 in patchy-extinction fields.
  - 31 of 32 are absent from GaiaBlur's full list.
  - So the gap at higher workload comes mainly from groups that GaiaBlur's frozen detection gates (excess ≥ 4 stars, z > 2) never turn into candidates. It is not mainly a ranking problem.

**Full lists: 48 HDBSCAN-only and 6 GaiaBlur-only.**
- Of the 48 HDBSCAN-only injections, 28 are in the crowded plane, 15 in patchy extinction and 5 in lower density.
- In the plane, the HDBSCAN-only misses occur at every membership (5, 5, 9 and 9 for 15, 25, 50 and 100 members). So crowding, not sparseness, is the driver.
- The 6 GaiaBlur-only injections are all small groups (15–25 members) in lower-density or extinction fields. 3 are on PM or parallax boundaries.

**Other causes checked.**
- No data-seam effect was identified. The fields were read from the local 10′ patch store, and no seam signature was seen in the discordant lists.
- Extinction edges were not mapped independently. TEST_EXTINCT_1 is the field where HDBSCAN gains most at W = 5 (16 vs 7).
- These regime statements come from the held-out test results. They should be treated as **exploratory** until confirmed on additional fields, especially the crowded-plane failure and the extended, high-contrast advantage.

**Duplicates.** Extra candidates matching an already-matched injection, over all matched injections: GaiaBlur 10, HDBSCAN 28.

## 9. Original (uninjected) fields: known clusters (supporting check)
Candidates matched to Hunt & Reffert (2023) clusters, with the top-N taken per field:
- **All 9 fields, full lists:** GaiaBlur 9 candidates (9 unique clusters) out of 264; HDBSCAN 85 candidates (69 unique) out of 618.
- **Held-out fields only:**
  - Top 1/deg²: GaiaBlur 5, HDBSCAN 10.
  - Top 2/deg²: GaiaBlur 5, HDBSCAN 15 (14 unique).
  - Top 5/deg²: GaiaBlur 6, HDBSCAN 28 (24 unique).
- The known clusters are mostly rich, catalogued systems. This check favours HDBSCAN at every workload. It does not support a GaiaBlur advantage for known-cluster recovery.

## 10. Runtime and peak memory (same PC: i7Win11B, 8 logical processors, 16 GB RAM)
Measured on the 36 held-out injected runs. Peak memory is tracemalloc, which counts Python allocations only. HDBSCAN's compiled allocations are under-counted, so the memory comparison is indicative only.

| Field type | Runs | GaiaBlur mean s (max) | HDBSCAN mean s (max) | GB peak MB (max) | HDB peak MB (max) |
|---|---|---|---|---|---|
| Crowded plane | 12 | 6.36 (6.61) | 85.09 (89.48) | 76.4 (78.8) | 25.8 (27.5) |
| Patchy extinction | 12 | 5.31 (5.67) | 10.22 (17.94) | 24.7 (28.4) | 5.1 (8.2) |
| Lower density | 12 | 6.26 (6.62) | 5.79 (6.20) | 22.0 (22.1) | 3.5 (3.6) |
| All | 36 | 5.98 (6.62) | 33.70 (89.48) | (78.8) | (27.5) |

- GaiaBlur takes about 6 s per field in every regime.
- HDBSCAN is about 13× slower in the crowded plane, but similar or faster in lower-density and sparse extinction fields.
- Overall, GaiaBlur is 5.6× faster per field.

## 11. Caveats
- Only 6 held-out fields, with 24 injections each, and 4 injected groups per realization. The field-level CIs are wide.
- The baseline is HDBSCAN-based and tuned over 4 configurations. A fully optimized published pipeline (for example pyUPMASK or HDBSCAN variants with membership post-processing) could perform differently.
- The HDBSCAN subsampling cap in crowded plane tiles may reduce its recall there. Even so, it recovers more plane injections than GaiaBlur.
- The synthetic groups use Plummer profiles and simple error models. Real groups can be irregular.
- The frozen GaiaBlur generation thresholds cap its candidate list at about 7 per deg². A lower gate could add candidates, but changing it after seeing the test results would be exploratory and would need new held-out fields.

## 12. Files
Written by the evaluation run:
- injection_manifest.csv, per_injection_results.csv, per_candidate_results.csv, runtime_memory_summary.csv, heldout_recall_workload_curve.csv, step3_heldout_results.json, original_fields_summary.csv
- step3_blind_eval.log

Written by the post-analysis:
- step3_curves_by_rule_post.csv (all four workload rules, with CIs)
- step3_per_injection_with_rules_post.csv
- step3_breakdowns_post.csv
- step3_per_field_post.csv
- step3_candidate_composition_post.csv
- step3_discordant_recoveries_post.csv
- step3_original_fields_known_at_workload_post.csv
- fig_step3_recall_vs_workload.png (primary comparison figure)
- fig_step3_breakdowns.png

Scripts: scripts\step3_prep_fields.py, scripts\step3_pilot_tune.py, scripts\step3_blind_eval.py, scripts\step3_post_analysis.py, scripts\step3_figures_post.py.
Commands: \`python scripts\step3_post_analysis.py\` and \`python scripts\step3_figures_post.py\`, run in this folder with Python 3.12.



