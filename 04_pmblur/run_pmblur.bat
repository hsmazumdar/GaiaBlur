@echo off
REM PMBlur-Now: proper-motion-sliced blurred star counts (read-only on G3_36; resumable)
REM Waits for G3_FillSouth-Now to finish, re-reading cells as the download completes them.
cd /d D:\Gaia_Hsm\G3_Code\PMBlur-Now
python pm_blur_run.py --workers 4 --workers2 3
echo.
echo Finished or stopped. Results: D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\REPORT.md  (rerun this file to continue)
pause
