# Predeclaration: fresh-field confirmation of the GaiaBlur blind injection result

Written: 2026-12-23 06:20:31 (IST, UTC+5:30), before any new field was extracted and before any method was run on any new field.
Approved by Himanshu at 06:17 IST on 23 Dec 2026 (text fixes as v7.1, then fresh-field confirmation; candidates matching known clusters are excluded from the inspection budget, and that is the primary rule).
Folder: F:\PaperSubmissions2026\GaiaBlur\V7_fresh_fields. All existing files, including the v5, v6 and v7 drafts and V6_step1_audit to V6_step4_report, are read only.

## 1. Purpose
Step 3 (V6_step3_blind) found that, at 1 candidate per deg^2 with the per-realization top-N rule, GaiaBlur recovered 55/144 injected groups against 40/144 for the HDBSCAN-based baseline (+10.4 pp). When candidates that match known Hunt & Reffert (HR23) clusters were removed before the top-N cut, the difference fell to +4.9 pp (55 vs 48), with an interval that includes zero. The review of V7 asked for this low-workload result to be confirmed on six or more new held-out fields, with the known-cluster handling rule and the 1 per deg^2 operating point fixed in advance, and with paired differences reported by field.

## 2. Frozen methods (unchanged from step 3)
- GaiaBlur: gb_exc4_bg3 (min_exc 4.0, bg_factor 3.0, z_floor 2.0).
- HDBSCAN-based baseline: hdb_m8_rob_cst (min_cluster_size 8, min_samples 8, robust scaling, pm_cst score, tile cap 35,000 stars, seed 101).
- Code: the functions in V6_step3_blind\scripts\step3_blind_eval.py (run_gaiablur_local, run_hdbscan_local, merge_candidates, match_candidates_1to1, generate_field_injections, load_hr23_in_field) are imported unchanged. The field loader is copied unchanged from step3_prep_fields.py, except for the field list and output folder.
- No tuning on the new fields. The v5 GaiaBlur reference settings are not run.

## 3. New fields
Six new 5 deg x 5 deg cutouts with a 2 deg x 2 deg search core (4.0 deg^2), the same geometry and star cuts as step 3 (Gaia DR3, G < 19, parallax >= 0.10 mas, from D:\Gaia_Hsm\G3_36). The regimes mirror the step 3 mix: two crowded Galactic-plane fields, two patchy-extinction fields and two lower-density fields.

| id | regime | l (deg) | b (deg) | description |
|---|---|---|---|---|
| NEW_PLANE_1 | crowded_plane | 310.0 | 0.0 | Crux/Centaurus plane, between TEST_PLANE_1 (l=290) and TEST_PLANE_2 (l=330) |
| NEW_PLANE_2 | crowded_plane | 350.0 | 0.0 | Scorpius plane |
| NEW_EXTINCT_1 | patchy_extinct | 174.0 | -14.0 | Taurus molecular cloud |
| NEW_EXTINCT_2 | patchy_extinct | 353.0 | +17.0 | rho Ophiuchi region |
| NEW_LOWDENS_1 | lower_density | 180.0 | +30.0 | Galactic anticentre, intermediate latitude |
| NEW_LOWDENS_2 | lower_density | 270.0 | -30.0 | Carina/Vela side, intermediate latitude |

Selection rule, fixed now: the centres above are final. A field is replaced only if its 5 deg x 5 deg cutout overlaps a step 3 field cutout or another new cutout, or if the star data for it cannot be read. "Overlap" means a centre separation below 7.1 deg (the diagonal of a 5 deg square is 7.07 deg). A replacement, if needed, will be the next centre in this ordered reserve list for the same regime, checked the same way, and the change will be reported as a deviation:
- crowded_plane: (l=50, b=0), (l=15, b=0)
- patchy_extinct: (l=160, b=-9) Perseus, (l=339, b=+9) Lupus
- lower_density: (l=220, b=+30), (l=100, b=-35)

Separations computed from the centres only (no star data read): every new centre is at least 17.25 deg from every other new centre and at least 20.0 deg from every step 3 centre. Nearest step 3 neighbour per new field: NEW_PLANE_1 20.0 deg (TEST_PLANE_1 and TEST_PLANE_2), NEW_PLANE_2 20.0 deg (TEST_PLANE_2), NEW_EXTINCT_1 31.9 deg (TEST_EXTINCT_2), NEW_EXTINCT_2 28.3 deg (TEST_PLANE_2), NEW_LOWDENS_1 28.9 deg (CAL_LOWDENS), NEW_LOWDENS_2 28.9 deg (TEST_PLANE_1). The field manifest will repeat these checks and add star counts and HR23 counts after extraction. Fields will not be changed on the basis of star counts, candidate counts or results.

## 4. Injections
The step 3 procedure and grid, unchanged: generate_field_injections with seed det_seed("inj_<field_id>_v6"), 6 realizations per field, 4 groups per realization, 24 injections per field, 144 in total. Same member counts (15, 25, 50, 100), r50 (0.08, 0.15, 0.30 deg), PM contrasts (0.5, 1.5, 3.0 sigma), parallax slices and bin-boundary placements, and the same separation rule between injected centres.

## 5. Matching and assignment (as in step 3)
- Position: within min(max(2 r50, 0.25 deg), 0.50 deg) of the injected centre.
- Proper motion: |dpmra| and |dpmdec| <= max(1.5 PM-bin widths, 1.0 mas/yr) of the group's slice.
- Parallax: same slice, or |dplx| <= 0.25 max(plx, 0.20).
- Known-cluster label: a candidate is "known" if it matches any HR23 cluster within 1.5 deg of the field centre under the same tolerances, using the cluster's r50, PM and parallax.
- One-to-one assignment: candidates are taken in descending score order. Each candidate is assigned to the nearest still-unassigned injected group that it matches, and each group is assigned at most one candidate. An injection counts as recovered if its assigned candidate is in the inspected set.
- Duplicate merging: candidates within 0.25 deg with PM agreeing within the PM tolerance are merged, keeping the higher score. Workload is counted after merging, in the 4 deg^2 core.

## 6. Workload rules
W is candidates inspected per deg^2; k = round(W x 4) per field realization.
- PRIMARY rule (excl_known): candidates labelled as known HR23 clusters are removed first. The remaining candidates are ranked by the method's own score, and the top k are inspected.
- SECONDARY rule (count_known): the step 3 primary rule. All candidates are ranked by score and the top k are inspected, so known clusters use up budget.

## 7. Operating points
PRIMARY operating point: W = 1 candidate per deg^2 (k = 4). Also reported: W = 0.5, 2, 3 and 5 per deg^2, and the full lists (every candidate left after the rule's exclusion).

## 8. Outcomes and uncertainty
- Per field: recovered injections out of 24 for each method, and the paired difference GaiaBlur minus HDBSCAN in percentage points, at each operating point, for both rules.
- Across fields: the mean of the six field-level paired differences, with
  (a) a field bootstrap 95% percentile interval (10,000 resamples of the 6 fields, seed 20261223), and
  (b) a paired t interval, mean +/- t(0.975, 5) x sd / sqrt(6).
  These field-level intervals are the primary uncertainty.
- Pooled: recovered injections out of 144 for each method and the pooled difference, with a field-realization block bootstrap 95% interval (36 blocks, 10,000 resamples) kept as a secondary, narrower interval.
- Also: the number of fields in which GaiaBlur is ahead, tied and behind.
- The same primary-rule, per-field analysis is repeated on the original six step 3 test fields, from the saved step 3 tables, for comparison. The twelve fields together are reported as a secondary pooled check.

## 9. Review item 2 checks (old and new fields)
- For each method, rule and operating point: the number of candidates actually inspected per realization (mean, min, max), the total inspected, and the number of field realizations that fell short of k.
- The exact matching tolerances and the one-to-one assignment rule, restated from the code.
- Pre-match rate: each realization's injected groups are placed on the original, uninjected field. An original-field candidate "pre-matches" if it meets the injection tolerances of at least one injected group of that realization. Reported: the fraction of original-field candidates that pre-match, and the fraction of injected groups that have at least one pre-matching original candidate, per method and field. Also, for comparison, the fraction of candidates in the injected runs that sit within 0.1 deg and the PM tolerance of a candidate of the same method in the original field.

## 10. How the questions will be answered
- "Does the advantage survive on the fresh fields?" Answered by the sign of the fresh-field difference at W = 1 under the primary rule, its size in pp, the field-level intervals, and the count of fields where GaiaBlur is ahead.
- "Does the crowded-plane failure repeat?" In step 3, GaiaBlur's full list recovered 6/48 plane injections against 34/48 for HDBSCAN. The failure is judged to repeat if, on the full lists in the two new plane fields combined, GaiaBlur recovers fewer than half as many injections as HDBSCAN.

## 11. Reporting
Every number in the report will come from the output files of this run. Deviations from this plan, if any, will be listed in the report.
