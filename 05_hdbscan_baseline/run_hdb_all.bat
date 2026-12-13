@echo off
cd /d D:\Gaia_Hsm\G3_Code\HDBBase-Now
set OMP_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
set MKL_NUM_THREADS=1
set NUMEXPR_NUM_THREADS=1
set LOKY_MAX_CPU_COUNT=1
python hdb_baseline.py hdb_fields.csv hdb_scores.csv --workers 7 >> hdb_run_console.log 2>&1
echo Finished. You can close this window.
