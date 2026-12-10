@echo off
setlocal
set PROTO=%1
if "%PROTO%"=="" set PROTO=focused
set PATH=%PATH%;C:\Program Files (x86)\OpenBabel-3.1.1

if not exist "data\receptors\raw\*.pdb" goto :noraw
if not exist "scripts\vina.exe" goto :novina

echo === 00 repair
python scripts\00_repair.py                            || goto :failed
echo === 01 ligands
python scripts\01_prepare_ligands.py                   || goto :failed
echo === 02 receptors
python scripts\02_prepare_receptors.py                 || goto :failed
echo === 02c renumber   (must precede 02b)
python scripts\02c_renumber.py                         || goto :failed
echo === 02b assign receptors and boxes
python scripts\02b_assign_receptors.py                 || goto :failed
echo === 03 dock  (control first, then 16 pairs) protocol=%PROTO%
python scripts\03_dock.py        --protocol %PROTO%    || goto :failed
echo === 04 H4 contacts
python scripts\04_contacts_h4.py --protocol %PROTO%    || goto :failed
echo === 05 H5 affinity
python scripts\05_affinity_h5.py --protocol %PROTO%    || goto :failed

echo.
echo Done. Check the redocking control in results\docking_scores_%PROTO%.csv
echo BEFORE reading anything else: both control rows must show rmsd_to_xtal under 2.0.
goto :eof

:noraw
echo.
echo STOP - data\receptors\raw\ has no .pdb files in it.
echo.
echo Steps 01 to 03 rebuild the structures from the original downloads, and this
echo package does not ship them (it ships what they produced). Download these
echo four into data\receptors\raw\ first:
echo.
echo   https://files.rcsb.org/download/5N2S.pdb
echo   https://files.rcsb.org/download/5MZP.pdb
echo   https://alphafold.ebi.ac.uk/files/AF-P30542-F1-model_v4.pdb    (A1)
echo   https://alphafold.ebi.ac.uk/files/AF-P29274-F1-model_v4.pdb    (A2A)
echo.
echo Do NOT point step 02 at the files already in data\receptors\ - the
echo *_clean_original.pdb ones still carry 5N2S's -1105 numbering offset and
echo have had their ligands removed, which is what makes 02b fail to classify.
echo.
echo If you only want the H4 and H5 numbers, run run_h4_h5.bat instead.
exit /b 1

:novina
echo.
echo STOP - scripts\vina.exe not found. Step 03 needs it.
echo Download vina_1.2.3_win.exe, rename it vina.exe, put it in scripts\.
echo If you only want the H4 and H5 numbers, run run_h4_h5.bat instead.
exit /b 1

:failed
echo.
echo FAILED at the step above. Nothing downstream was run.
exit /b 1
