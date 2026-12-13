@echo off
REM BlurDiag-Now overnight run: dust comparison + cluster recovery on G3_36 (read-only)
cd /d D:\Gaia_Hsm\G3_Code\BlurDiag-Now
python blur_diag_run.py --stop-at 04:45 --workers 4
echo.
echo Finished. Results in D:\Gaia_Hsm\G3_Code\BlurDiag-Now\out  (summary.md, *.png, *.csv)
pause
