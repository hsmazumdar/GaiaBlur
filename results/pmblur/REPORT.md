# PMBlur results (empirical noise per sky group, floored at Poisson)

Stars read: 1,403,258,821 in 2,326,425 patches.

## Cluster recovery: pm-sliced vs counts-only (same z, same controls)
- clusters evaluated: 7,032; control positions: 21,096
- AUC vs controls: pm-sliced 0.689, counts-only 0.562

- control false-positive rate 1%: detected pm-sliced 19.1%, counts-only 3.2%, either 20.3%
- control false-positive rate 5%: detected pm-sliced 42.0%, counts-only 9.1%, either 45.5%

| members N | pm-sliced | counts-only | n |
|---|---|---|---|
| (0.0, 50.0] | 6% | 2% | 3271 |
| (50.0, 100.0] | 14% | 2% | 1796 |
| (100.0, 300.0] | 35% | 3% | 1471 |
| (300.0, 1000.0] | 76% | 9% | 390 |
| (1000.0, 1000000000.0] | 88% | 52% | 104 |

| distance pc | pm-sliced | counts-only | n |
|---|---|---|---|
| (0.0, 500.0] | 26% | 4% | 610 |
| (500.0, 1000.0] | 32% | 2% | 972 |
| (1000.0, 2000.0] | 19% | 1% | 1777 |
| (2000.0, 4000.0] | 13% | 2% | 2701 |
| (4000.0, 1000000.0] | 20% | 10% | 972 |

| parallax slice | pm-sliced | counts-only | n |
|---|---|---|---|
| far | 17% | 6% | 2334 |
| mid | 16% | 2% | 3188 |
| near | 30% | 3% | 1510 |

## Blind pm peaks
- threshold z > 15.3; 427 peaks, 359 match a catalogued cluster (position and pm); 42 unmatched outside the Magellanic Clouds -> pm_unmatched_peaks.csv; 36 of them away from download-fill boundaries -> pm_unmatched_clean.csv

![recovery](fig_pm_recovery.png)

![sky](fig_pm_skymaps.png)
