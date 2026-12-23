# GaiaBlur V6 — Step 4: Decision report

Prepared 23 Dec 2026, about 01:15 IST. Brief: ClaudeToDoV6.docx, section 4.
Folder: F:\PaperSubmissions2026\GaiaBlur\V6_step4_report.
Inputs, all read-only: V6_step1_audit\STEP1_REPORT.md, V6_step2_ablation\STEP2_REPORT.md and STEP2_C_THRESHOLD_NOTE.md, and V6_step3_blind\STEP3_REPORT.md with its tables.

## Question from the brief
At the same number of candidates to inspect, can GaiaBlur recover sparse co-moving stellar groups that a standard Gaia cluster finder misses, and under what conditions?

## 1. Evidence summary
**Step 1 (v5 audit).**
- The v5 catalogue-recovery figures were reproduced: 19.1% vs 3.2% at a 1% control false-positive rate, and 42.0% vs 9.1% at 5%.
- This is recovery of catalogued clusters whose positions and apertures are known. It is not a blind search.
- The polar zero-count handling does not affect the benchmark, but it matters for blind searches near the poles.

**Step 2 (ablation, held-out western hemisphere, 3,164 clusters).**
- At a 1% control false-positive rate: counts only (A) 2.59% (82/3,164), plus parallax slices (B) 4.99% (158/3,164), plus proper-motion bins (C) 19.88% (629/3,164).
- Parallax adds +2.40 pp. Proper-motion binning adds +14.89 pp, which is most of GaiaBlur's catalogue-recovery power.
- The calibrated union of A, B and C reaches only 10.97% (347/3,164). The v5 "either method" figure was inflated and should not be quoted.
- The 5% threshold for C is boundary-censored (−1e9 placeholder; see STEP2_C_THRESHOLD_NOTE.md). The 1% results are unaffected.

**Step 3 (blind injections on real Gaia backgrounds).**
- 144 held-out injections in 6 independent fields. Both methods were tuned on 3 separate calibration fields, and all settings were frozen before testing.
- At the frozen settings, GaiaBlur produces about 7.0 merged candidates per deg² and the HDBSCAN-based baseline about 17.0. Raw match counts are therefore not comparable.
- **Workload matching (primary rule).** In each field realization, each method's candidates are ranked by its own score, and the top round(W × 4) are kept. Both methods then have exactly the same inspection budget in every field.

## 2. Where GaiaBlur wins, by how much, and at what workload
Held-out recall, primary per-realization top-N rule:

| Workload (candidates/deg²) | GaiaBlur | HDBSCAN baseline | Difference |
|---|---|---|---|
| 0.25 | 22/144 (15.28%) | 12/144 (8.33%) | +6.94 pp |
| 0.5 | 37/144 (25.69%) | 21/144 (14.58%) | +11.11 pp |
| 1.0 | 55/144 (38.19%) | 40/144 (27.78%) | +10.42 pp (realization-block 95% CI [+4.86, +16.67]; field CI [+2.08, +20.83]) |
| 1.5 | 59/144 (40.97%) | 53/144 (36.81%) | +4.17 pp |
| 2.0 | 63/144 (43.75%) | 62/144 (43.06%) | +0.69 pp (CI [−3.47, +4.86]) |

- **Low inspection budgets (≤ 1 candidate/deg²).** GaiaBlur wins by about 7–11 pp under the primary rule. Under the global-threshold rule the lead is larger: +17.36 pp at W = 1 (59/144 vs 34/144).
- **Where the low-workload win occurs.** It is concentrated in the lower-density and patchy-extinction fields:
  - Lower density at W = 1: 31/48 vs 21/48.
  - Patchy extinction at W = 1: 19/48 vs 14/48.
  - Crowded plane at W = 1: 5/48 vs 5/48.
- **Which groups.** GaiaBlur's exclusive recoveries are mostly small (15–25 members), extended (r50 = 0.30°) and high-contrast groups in lower-density fields.
- **Cost.** GaiaBlur takes about 6 s per 4 deg² core in every regime. HDBSCAN takes about 85 s in the crowded plane and 6–10 s elsewhere. Overall GaiaBlur is about 5.6× faster (5.98 s vs 33.70 s per field).

## 3. Where GaiaBlur loses
| Workload (candidates/deg²) | GaiaBlur | HDBSCAN baseline | Difference |
|---|---|---|---|
| 3.0 | 64/144 (44.44%) | 75/144 (52.08%) | −7.64 pp |
| 5.0 | 68/144 (47.22%) | 94/144 (65.28%) | −18.06 pp (realization-block CI [−25.69, −10.42]; field CI [−29.86, −5.56]) |
| Full frozen lists (unmatched) | 72/144 (50.00%) at 7.04/deg² | 114/144 (79.17%) at 16.99/deg² | −29.17 pp |

- **Moderate to high workload (≥ 3 candidates/deg²).** HDBSCAN is ahead, and the gap grows with workload.
- **Crowded plane.** GaiaBlur recovers only 6/48 injections with its full list, against 34/48 for HDBSCAN.
- **Compact or low-contrast groups.** At W = 5, r50 = 0.08° gives 18/48 vs 34/48, and low PM contrast gives 18/48 vs 34/48.
- **Cause of the gap.** Of the 32 injections that only HDBSCAN recovered at W = 5, 31 are absent from GaiaBlur's full candidate list. They were never generated, not merely ranked low. The frozen GaiaBlur detection gates miss them.
- **Known clusters (original fields, supporting check).** Among the top 5 candidates/deg² in the held-out fields, 6 candidates match Hunt & Reffert (2023) clusters for GaiaBlur and 28 for HDBSCAN. On full lists over all 9 fields, the counts are 9 vs 85.
- **Known systems counted as free.** If candidates that match known clusters are removed before applying the budget, GaiaBlur's lead at W = 1 shrinks to +4.86 pp (55 vs 48; CI includes 0), and HDBSCAN leads at W = 2 by 6.94 pp (63 vs 73).

## 4. Does the advantage persist across independent fields?
- **At W = 1 (primary rule):** GaiaBlur is ahead in 4 of 6 held-out fields and tied in 2.
  - TEST_LOWDENS_2: 17 vs 9
  - TEST_LOWDENS_1: 14 vs 12
  - TEST_EXTINCT_1: 6 vs 2
  - TEST_EXTINCT_2: 13 vs 12
  - TEST_PLANE_1: 2 vs 2
  - TEST_PLANE_2: 3 vs 3
  - The field-bootstrap CI excludes zero ([+2.08, +20.83] pp).
- **At W = 2:** ahead in 2 fields, tied in 1, behind in 3. No consistent advantage.
- **At W = 5:** ahead only in TEST_LOWDENS_2 (21 vs 19). Behind in the other 5.
- **Conclusion.** The low-workload advantage is consistent in direction outside the crowded plane, but it rests on only 6 fields and is modest in 3 of the 4 fields where it appears. The crowded-plane failure is consistent across both plane fields.

## 5. Publication recommendation
The evidence supports a **narrow, specific use case, not a general claim** that GaiaBlur outperforms standard cluster finders.

**Supported statement.** In lower-density and moderately crowded fields, at a low inspection budget (about 1 candidate per deg² or fewer), GaiaBlur recovers more injected co-moving groups than an HDBSCAN-based search at the same workload. It does so at roughly constant, low compute cost (about 6 s per 4 deg² field). It also finds a few small, extended, high-contrast groups that HDBSCAN misses.

**Not supported.**
- Higher recovery overall. At 3 or more candidates per deg², HDBSCAN recovers substantially more.
- Recovery in the crowded Galactic plane, where GaiaBlur recovers 6/48 against 34/48.
- Better recovery of known catalogued clusters in blind fields.

**Recommendation.**
1. Revise the manuscript only as a methods paper with a limited claim: GaiaBlur as a fast, low-workload, first-pass candidate generator for sparse co-moving groups in low- to moderate-density fields. Report the matched-workload curves, including where HDBSCAN wins.
2. Remove or correct these points:
   - Present the v5 catalogue-recovery ratios (19.1% vs 3.2%) as catalogue recovery at known positions, not as blind discovery.
   - Drop the uncalibrated "either method" union figure.
   - Report variant C alone, and note the censored 5% threshold.
3. Label the regime findings from Step 3 as exploratory until they are checked on additional held-out fields. These are the crowded-plane failure and the extended, high-contrast advantage.
4. If a revision with this limited claim is not wanted, release GaiaBlur as a reproducible benchmark and teaching resource, with the Step 1–3 code, manifests and results.

## 6. Suggested next work (not started)
- Confirm the low-workload advantage and the crowded-plane failure on 6 or more new held-out fields.
- Test, on calibration fields only, whether looser GaiaBlur generation gates extend its candidate list beyond about 7 per deg² and recover the compact or low-contrast groups. Then freeze the new settings before any new test.
- Compare against a published pipeline, such as a pyUPMASK-style or membership-cleaned HDBSCAN search.

## 7. Reproducibility
- Step 3 outputs are in F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind. See STEP3_REPORT.md, section 12, for the file list.
- Primary figure: V6_step3_blind\fig_step3_recall_vs_workload.png.
- Breakdown figure: V6_step3_blind\fig_step3_breakdowns.png.
- Commands:
  - \`python scripts\step3_blind_eval.py\`
  - \`python scripts\step3_post_analysis.py\`
  - \`python scripts\step3_figures_post.py\`

