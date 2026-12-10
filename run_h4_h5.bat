@echo off
setlocal
set PROTO=%1
if "%PROTO%"=="" set PROTO=focused

echo === 00 repair  (safe to run any number of times)
python scripts\00_repair.py                            || goto :failed
echo.
echo === 04 H4 contacts   protocol=%PROTO%
python scripts\04_contacts_h4.py --protocol %PROTO%    || goto :failed
echo === 05 H5 affinity   protocol=%PROTO%
python scripts\05_affinity_h5.py --protocol %PROTO%    || goto :failed

echo.
echo Done. results\h4_contacts_%PROTO%.csv and results\h5_affinity_%PROTO%.csv rewritten.
echo Open dashboard.html to read them.
echo.
echo This runs the ANALYSIS only - steps 01 to 03 (ligand prep, receptor prep,
echo docking) are already done and their output ships in this package. To redo
echo them you need the raw PDB downloads and Vina: run run_full_pipeline.bat,
echo which checks for both and tells you what is missing.
goto :eof

:failed
echo.
echo FAILED at the step above. Nothing downstream was run.
exit /b 1
