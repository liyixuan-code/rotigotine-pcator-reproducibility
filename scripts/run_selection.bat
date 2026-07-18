@echo off
setlocal
set ROOT=%~dp0..
set MODE=%1
if "%MODE%"=="" set MODE=locked
set OUT=%2
if "%OUT%"=="" set OUT=%ROOT%\results\selection\%MODE%
set EXTRA=
if /I "%MODE%"=="consensus" set EXTRA=--n-init 5 --jobs 2
python "%ROOT%\scripts\select_conformers.py" --feature-table "%ROOT%\data\pca\feature_table.csv" --sdf "%ROOT%\data\conformers\initial_conformer_pool.sdf" --output-dir "%OUT%" --mode "%MODE%" %EXTRA%
if errorlevel 1 exit /b 1
if /I "%MODE%"=="locked" (
  python "%ROOT%\scripts\validate_selection.py" "%OUT%" --require-locked-set
) else (
  python "%ROOT%\scripts\validate_selection.py" "%OUT%"
)
