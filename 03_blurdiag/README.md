# BlurDiag-Now

Overnight diagnostic on the G3_36 Gaia DR3 patch grid (read-only). Results go to `out\`.

Run: double-click `run_overnight.bat`, or
`python blur_diag_run.py --stop-at 07:30` (re-running resumes where it stopped).

| Stage | What it does | Main outputs |
|---|---|---|
| env | installs missing packages (dustmaps, astroquery, ...) | — |
| fetch | SFD dust map; Hunt & Reffert 2023 clusters (VizieR J/A+A/673/A114) | `sfd_ebv_grid.npy`, `hunt_reffert_2023_clusters.csv` |
| recount | star count of every 10'x10' patch (-1 = file missing) | `counts_grid.npy` (1080 Dec rows x 2160 RA cols) |
| dust | log star density vs E(B-V) at sigma 0, 0.5, 1.5 deg; residuals after a linear (l,b) detrend in 5x2 deg cells; shuffled control; zero/missing patches vs dust | `dust_results.json`, `dust_binned.csv`, `fig_dust_*.png` |
| clusters | difference-of-Gaussian significance maps (10', 20', 40' kernels; background 5x); recovery of catalogued clusters vs 3 control positions at the same latitude; blind peaks z>5 matched to the catalogue | `cluster_results.json`, `cluster_recovery.csv`, `blind_peaks.csv`, `fig_detection_maps.png`, `fig_cluster_recovery.png` |
| pm | proper-motion coherence (aperture vs annulus, 0.5 mas/yr grid) for 800 known clusters, 500 controls, up to 3000 unmatched peaks; stops at --stop-at | `pm_results.csv`, `pm_summary.json`, `candidates_pm_confirmed.csv` |
| report | collects the JSON results | `summary.md` |

Tested 6 Dec 2026 on the April checkpoint with synthetic dust/catalogue: a dust map depending only on
latitude gives within-cell rho ~ 0 (no false signal); a planted co-moving cluster is recovered at
PM significance 75 with the right proper motion.
