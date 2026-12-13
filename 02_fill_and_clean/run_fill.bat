@echo off
REM Re-download incomplete G3_36 cells (resumable). Since 9 Dec 2026 old patches go to G:\Gaia_Hsm\G3_36_replaced (My Passport) to save space on D:
cd /d D:\Gaia_Hsm\G3_Code\G3_FillSouth-Now
python fill_south.py --backup G:\Gaia_Hsm\G3_36_replaced --min-free-gb 10
echo.
echo Finished or stopped. Rerun this file to continue.
pause
