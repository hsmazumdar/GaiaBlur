@echo off
REM Round 2 (10 Dec 2026): re-download the 6,486 northern cells whose stars lack proper motion (old 5-column gap fill).
REM Same script as G3_FillSouth-Now; own state folder; old files backed up to G:\Gaia_Hsm\G3_36_replaced
cd /d D:\Gaia_Hsm\G3_Code\G3_FillPM-Now
python fill_south.py --backup G:\Gaia_Hsm\G3_36_replaced --min-free-gb 10
echo.
echo Download finished or stopped. Rerun this file to continue.
pause
