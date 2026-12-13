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
