# GaiaBlur: multi-scale blurred Gaia DR3 star counts

Code and result tables for the paper

> H. S. Mazumdar, *Multi-scale blurred Gaia DR3 star counts as an astrophysical diagnostic: a computational validation study*, submitted to The Open Journal of Astrophysics (2026).

The method bins 1,403,258,821 Gaia DR3 stars (parallax available, RUWE < 1.4) into 2.33 million 10′ × 10′ patches and compares blurred maps with a five-times wider background. It does this in total counts and in 32 × 32 proper-motion bins for three parallax slices. Everything runs on a desktop PC.

## Folders, in the order the analysis was run

| Folder | What it does | Main scripts |
|---|---|---|
| `01_grid_build` | Downloads Gaia DR3 by sky box through the ESA TAP service and builds the G3_36 grid: 360 × 180 one-degree cells, each split into 6 × 6 patch files `X{ra:03d}/Y{dec+90:03d}/{sx}_{sy}.csv`. Also checks the grid against the archive. | `gaia_dr3_box_downloader.py`, `split_merged_to_36.py`, `GaiaMasterBuilder.py`, `blank_bins_gaia_download.py`, `fill_empty_g3_36_bins.py`, `validate_g3_36_*.py` |
| `02_fill_and_clean` | Re-downloads incomplete cells with the grid's own selection (`parallax IS NOT NULL AND ruwe < 1.4`), finds cells whose rows lack proper motion, and removes repeated rows (round 3). Old files are backed up before they are rewritten. | `probe_filter.py`, `fill_south.py`, `scan_pmnull.py`, `scan_duplicates.py`, `dedup_g3.py`, `audit_completeness.py` |
| `03_blurdiag` | Total-count diagnostics: dust (SFD E(B−V)) against star-count deficit, difference-of-Gaussian cluster maps, blind peak search, and SIMBAD identification of peaks. | `blur_diag_run.py`, `identify_peaks.py`, `prep_blurdiag_fullsky3.py` |
| `04_pmblur` | Proper-motion-sliced counts: recovery of the 7,032 Hunt & Reffert (2023) clusters against 21,096 control fields at empirical false-positive rates, plus the proper-motion blind search. | `pm_blur_run.py`, `simbad_pm_peaks.py` |
| `05_hdbscan_baseline` | HDBSCAN (scikit-learn, `min_cluster_size = min_samples = 10`, leaf selection) on the same clusters and control fields, for comparison. | `hdb_baseline.py`, `hdb_spot.py` |
| `06_candidate_check` | Star extraction and SIMBAD search around the strongest blind-peak candidates. | `cand_extract.py`, `cand_simbad.py` |

The `.bat` files are the Windows launchers used for the runs.

Each folder also has its own `README.md` where one existed during the work.

## Results

`results/` holds the final tables behind the paper's numbers:

- `results/blurdiag/`: dust correlation (`dust_results.json`, `dust_binned.csv`), cluster recovery from total counts (`cluster_recovery.csv`, `cluster_results.json`), blind peaks (`blind_peaks.csv`) and the run summary (`summary.md`). These come from the final run after round-3 cleaning.
- `results/pmblur/`: per-cluster and per-control scores (`cluster_eval.csv`), recall at fixed false-positive rates and AUC (`eval_results.json`), and the proper-motion blind peaks with SIMBAD matches.
- `results/hdbscan/`: the 28,128 fields scored (`hdb_fields.csv`), HDBSCAN scores (`hdb_scores.csv`), summary (`hdb_results.json`), and a repeat run of 100 random fields that gave identical scores (`hdb_rescore.csv`).
- `results/candidate_check/`: SIMBAD objects around the candidates.

## Data

The Gaia DR3 data are public through the ESA Gaia Archive (`gaiadr3.gaia_source`). The grid itself is about 1.4 billion rows and is not included here; `01_grid_build` and `02_fill_and_clean` rebuild it. The SFD dust map is fetched with `dustmaps`, and the Hunt & Reffert (2023) catalogue from VizieR (J/A+A/673/A114), by `blur_diag_run.py`.

## Running

```
pip install -r requirements.txt
```

Python 3.10 or later is assumed.

The scripts' default paths point to the author's machine (for example `D:\Gaia_Hsm\G3_36`). Pass your own with the `--g3`, `--g3-root` or similar options shown by `python <script> --help`, or edit the path constants at the top of the few scripts that have no option.

The long runs (grid download, `pm_blur_run.py`, `hdb_baseline.py`) take hours and are resumable: run the same command again to continue.

## Licence and citation

Code: MIT licence (`LICENSE`). If you use this work, please cite the paper (`CITATION.cff`).

## Acknowledgements

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). This research has made use of the SIMBAD database, operated at CDS, Strasbourg, France.


## Revision analyses (V6 audit, ablation, blind injection test and V7 fresh-field confirmation)

Added on 23 Dec 2026. These folders hold the code, manifests, predeclared design, reports, figures and result tables of the analyses made for the revised manuscript (draft V7.2). The folders keep the names they had during the work, because the scripts refer to each other by those names. The 13 Dec folders `01_grid_build` to `06_candidate_check` and `results/` are unchanged.

| Folder | What it does | Main scripts |
|---|---|---|
| `V6_step1_audit` | Reproduces the v5 catalogue-recovery benchmark (recovery at 1% and 5% false-positive rates, AUC, Tables 3 and 4) from the per-cluster scores, and audits the catalogue selection, the subset by cluster type (with the Hunt & Reffert 2024 types), the declination dependence, the polar edge and mask, and injections. Report: `STEP1_REPORT.md`. | `scripts/recompute_v5.py`, `scripts/selection_subsets.py`, `scripts/saved_maps_by_declination.py`, `scripts/injection_declination.py`, `scripts/polar_edge_and_mask_check.py`, `scripts/polar_excess_check.py`, `scripts/coverage_uniform_test.py`, `scripts/uniform_diag.py` |
| `V6_step2_ablation` | Ablation on the same parent sample: counts only (A), plus parallax slices (B), plus proper-motion bins (C), with a spatially separated calibration and test split. Report: `STEP2_REPORT.md`; threshold note: `STEP2_C_THRESHOLD_NOTE.md`. | `scripts/step2_build_ab_maps.py`, `scripts/step2_ablation_eval.py` |
| `V6_step3_blind` | Blind injection test on real Gaia fields: synthetic co-moving groups injected into 6 held-out fields (144 injections), GaiaBlur compared with an HDBSCAN-based baseline at the same number of candidates to inspect. Settings were tuned on 3 calibration fields only and then frozen. Report: `STEP3_REPORT.md`. | `scripts/step3_prep_fields.py`, `scripts/step3_pilot_tune.py`, `scripts/step3_blind_eval.py`, `scripts/step3_post_analysis.py`, `scripts/step3_figures_post.py` |
| `V6_step4_report` | Summary report of steps 1 to 3 (`STEP4_REPORT.md`) and a copy of the step 3 recall-versus-workload figure. | none |
| `V7_fresh_fields` | Predeclared confirmation on 6 new held-out fields (144 new injections), with the primary rule and the 1 candidate per deg² operating point fixed in advance. `PREDECLARATION.md` was written at 06:20 IST on 23 Dec 2026, before any new field was extracted. Report: `FRESH_FIELDS_REPORT.md`. `logs/baseline_hashes_before.tsv` lists the SHA256 hashes of the files that existed before the run. | `scripts/fresh_prep_fields.py`, `scripts/fresh_blind_eval.py`, `scripts/fresh_analysis.py`, `scripts/fresh_combined.py`, `scripts/fresh_figures.py`, `scripts/sep_check.py`, `scripts/sep_check2.py` |

### Frozen settings and workload rules

- GaiaBlur: `gb_exc4_bg3` (`min_exc` 4.0, background factor 3.0, `z_floor` 2.0).
- HDBSCAN-based baseline: `hdb_m8_rob_cst` (`min_cluster_size` 8, `min_samples` 8, robust scaling, `pm_cst` score, tile cap 35,000 stars, seed 101). It is a baseline built for this comparison, not a published pipeline.
- Both are defined in `V6_step3_blind/scripts/step3_blind_eval.py`. `V7_fresh_fields/scripts/fresh_blind_eval.py` imports those functions unchanged.
- Workload W is the number of candidates inspected per deg²; each field realization has a 2° × 2° search core (4.0 deg²), so k = round(W × 4) candidates per realization.
- **Primary rule (`excl_known`):** candidates that match known Hunt & Reffert (2023) clusters are removed first. The remaining candidates are ranked by the method's own score, and the top k are inspected. The primary operating point is W = 1 per deg².
- **Secondary rule (`count_known`):** all candidates are ranked by score and the top k are inspected, so candidates matching known clusters use up part of the budget.
- Fields: 5° × 5° cutouts of Gaia DR3 stars with G < 19 and parallax ≥ 0.10 mas, taken from the G3_36 grid.

### Reproducing the revision results

The scripts were written for the author's machine and contain absolute paths, for example `F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind` for the output folders and `D:\Gaia_Hsm\G3_36`, `D:\Gaia_Hsm\G3_Code\PMBlur-Now` and `D:\Gaia_Hsm\G3_Code\BlurDiag-Now` for the inputs. Before re-running, point these constants (near the top of each script) to your copy of this repository and to your local data. The folder names used here are the same as in those paths, so keeping the repository layout is enough for the references between folders. `V7_fresh_fields/scripts/fresh_combined.py` reads `..\V6_step3_blind\...` relative to the current folder, so run it from inside `V7_fresh_fields`.

Inputs that are not in this repository, because they are large:

- the G3_36 grid (`D:\Gaia_Hsm\G3_36`), rebuilt by `01_grid_build` and `02_fill_and_clean`;
- the v5 run outputs `counts_full.npy`, `groups.npy`, `z_counts.npz`, `pm_zmax.npz` and `cluster_eval.csv` (`cluster_eval.csv` is in `results/pmblur/`);
- the Hunt & Reffert (2023) catalogue (`hunt_reffert_2023_clusters.csv`, VizieR J/A+A/673/A114). The Hunt & Reffert (2024) catalogue used in step 1 is included as `V6_step1_audit/hunt_reffert_2024_clusters.tsv`.

The cached field cutouts (`fields_cache/*.npz`, about 400 MB) and the step 2 ablation maps (`.npy`/`.npz`, about 180 MB) are not included. The preparation scripts rebuild the cutouts from the grid.

Commands, in order (run each step's scripts from that step's folder unless noted):

1. Step 1: `python scripts\recompute_v5.py <cluster_eval.csv> <output folder>`, then the other `scripts/*.py` in `V6_step1_audit`.
2. Step 2: `python scripts\step2_build_ab_maps.py`, then `python scripts\step2_ablation_eval.py`.
3. Step 3: `python scripts\step3_prep_fields.py`, `python scripts\step3_pilot_tune.py`, `python scripts\step3_blind_eval.py`, `python scripts\step3_post_analysis.py`, `python scripts\step3_figures_post.py`.
4. Fresh fields: from `V7_fresh_fields`, `python scripts\fresh_prep_fields.py`, `python scripts\fresh_blind_eval.py`, `python scripts\fresh_analysis.py`, `python scripts\fresh_combined.py`, `python scripts\fresh_figures.py`.

Without re-running anything, the tables of the revised manuscript can be checked against the saved result tables, for example `V6_step3_blind/step3_curves_by_rule_post.csv`, `V7_fresh_fields/summary_recall_by_workload.csv`, `V7_fresh_fields/summary_per_field.csv` and `V7_fresh_fields/summary_combined_12_fields.csv`. The runs used Python 3.12.
