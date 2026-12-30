@echo off
setlocal
cd /d "%~dp0"
set PYTHONUTF8=1
if exist ".venv\.cellfield_ready" goto run
where py >nul 2>nul
if errorlevel 1 goto python
py -3.11 setup_cellfield.py --offline
if errorlevel 1 goto fail
goto ready
:python
python setup_cellfield.py --offline
if errorlevel 1 goto fail
:ready
echo ok> ".venv\.cellfield_ready"
:run
".venv\Scripts\python.exe" cf.py serve --open
if errorlevel 1 goto fail
exit /b
:fail
echo Check 64-bit Python 3.11, Windows package, permissions and port 8765.
pause
exit /b 1
