@echo off
REM 11 Dec 2026 round 3: remove repeated rows in original cells (backups on G:), then PMBlur out_v5, SIMBAD, BlurDiag out_fullsky3
cd /d D:\Gaia_Hsm\G3_Code\PMBlur-Now
echo === step 1: find and remove repeated rows
python dedup_g3.py out_v5\dedup --fix --workers 6
echo === step 2: PMBlur cell updates
python pm_blur_run.py --out out --fill-dir D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\dedup\fill --stages pass1 --reopen --no-wait
echo === step 3: detection + comparison (out_v5)
python pm_blur_run.py --out out_v5 --src out --noise empirical --stages pass2,eval,report --workers2 3
echo === step 4: SIMBAD check
python simbad_pm_peaks.py out_v5
echo === step 5: BlurDiag full sky (out_fullsky3)
python prep_blurdiag_fullsky3.py
cd /d D:\Gaia_Hsm\G3_Code\BlurDiag-Now
python blur_diag_run.py --out out_fullsky3 --stages dust,clusters,pm,report --stop-at 10:00
echo.
echo Round 3 chain finished. Results: PMBlur-Now\out_v5 and BlurDiag-Now\out_fullsky3
pause
