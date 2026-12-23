# Step 2 Technical Note: Variant C Calibration Threshold at 5% Target FPR (`-1000000000.0`)

Prepared 23 Dec 2026 (IST). Companion note to `STEP2_REPORT.md` (preserved read-only).

## 1. Why the Reported 5% Threshold for Variant C Is `-1000000000.0`
In `STEP2_REPORT.md` (Section 2, 5% target calibration FPR on `Cal East -> Test West`), Variant C reports a calibration threshold of `-1000000000.0000`, with held-out recall **45.07% (1,426/3,164)** and held-out control exceedance **5.54% (526/9,492)**.

This is **not an evaluation bug**; it is the `-1e9` sentinel substituted for `-inf` in `step2_ablation_eval.py`, caused by two pre-filters built into the v5 `PMBlur` (`pm_blur_run.py`) pipeline:
1. **Minimum-excess gate (`pm_blur_run.py`, line 351)**: Any sky patch whose PM-bin smoothed excess is `< MIN_EXCESS` (`6.0` stars above background inside the kernel) is set to `NaN` and then mapped to `-inf` when forming `pm_zmax.npz`.
2. **PM-bin match gate (`pm_blur_run.py`, lines 524-525)**: When scoring a target or matched control, only pixels where the winning PM bin (`arg`) falls within `tol` of the cluster's proper motion contribute; if no pixel in the aperture satisfies both `exc >= 6.0` and the PM-bin match, the score is `-inf`.

As a result, the Variant C score distribution has a large point mass at `-inf`:
- **Calibration East (`cal_east`) controls**: only **381/7950 (4.79%)** have a finite `z_C`; the remaining **7569/7950 (95.21%)** are `-inf` (mapped to `-1e9`).
- **Held-out Test West (`test_west`) controls**: **526/9492 (5.54%)** have a finite `z_C`; **8966/9492 (94.46%)** are `-inf`.
- **Guard band (`guard`) controls**: **153/3636 (4.21%)** have a finite `z_C`.
- **Clusters**: **1084/2650 (40.91%)** finite in `cal_east`; **1426/3164 (45.07%)** finite in `test_west`.

Because strictly fewer than 5% (4.79%) of `cal_east` controls are finite, the 95th percentile (`q95`) of `cal_east` controls lands inside the `-1e9` point mass. With the strict exceedance rule `score > threshold`, `z_C > -1e9` selects **every finite `z_C` score** — i.e., the binary pre-filter (at least one PM-matched pixel in the aperture with `exc >= 6.0`).

## 2. Is the 5% Comparison Still Meaningful?
- **At 1% target FPR (primary operating point): completely unaffected.** `q99` on `cal_east` controls is **+4.8216** (and **+4.9942** on `test_west`), well inside the continuous finite tail. Held-out control exceedances are tightly matched across variants: A = 0.91% (86/9,492), B = 1.02% (97/9,492), C = 1.06% (101/9,492). The 1% ablation findings (`A -> B: +2.40 pp`, `B -> C: +14.89 pp`) are unaffected.
- **At 5% target FPR on `Cal East -> Test West`: boundary-censored but informative with a caveat.** Because `cal_east` has 4.79% finite controls, the threshold cannot be tuned continuously to 5.00% on `cal_east`; it sits at the 4.79% pre-filter boundary, which transfers to **5.54% (526/9,492, 95% CI [4.94%, 6.20%])** on `test_west` — slightly above A (3.98%, 378/9,492) and B (4.62%, 439/9,492).
- **Reverse fold (`Cal West -> Test East`) is NOT censored at 5%:** `test_west` has 5.54% finite controls (`> 5%`), so its 95th percentile is a finite positive threshold (`z_C = 2.0506`), yielding **4.16% (331/7,950)** control exceedance and **36.76% (974/2,650)** recall on `cal_east` (`B -> C = +23.13 pp`, 95% CI `[+18.77, +27.36]`).
- **Sensitivity check on `test_west` at a finite threshold (`z_C > 2.0506`):** At `z_C > 2.0506`, `test_west` control exceedance drops to **5.00% (475/9492)** (matching the 5% target), and Variant C recall on `test_west` is still **41.62% (1317/3164)** (vs B = 12.77%, 404/3,164 — still a +28.86 pp gain). Thus proper-motion binning dominates regardless of the `-inf` boundary, though any manuscript table reporting the 5% point should explicitly note that `pm_zmax` is pre-censored at `exc >= 6.0` (4.79% finite controls on `cal_east`).
