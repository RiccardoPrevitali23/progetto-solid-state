@echo off
cd /d "%~dp0"
python kp_app.py
if errorlevel 1 pause
