@echo off
cd /d "%~dp0"
set PY=.venv\Scripts\python.exe
if not exist %PY% (
  echo Creo l'ambiente virtuale .venv ...
  python -m venv .venv || (echo Serve Python da python.org & pause & exit /b 1)
)
%PY% -c "import numpy, matplotlib, spglib, seekpath, gemmi" 2>nul || %PY% -m pip install -r requirements.txt
%PY% kp_app.py
if errorlevel 1 pause
