@echo off
rem Opens VirusMAPPERs window on Windows. Double-click it.
cd /d "%~dp0"
set "PY="
py -3 --version >nul 2>&1 && set "PY=py -3"
if not defined PY python --version >nul 2>&1 && set "PY=python"
if not defined PY (
  echo Python is not installed. Get it from https://www.python.org/downloads/
  echo and tick "Add python.exe to PATH" in its installer. Then start this again.
  pause
  exit /b 1
)
%PY% packaging\start.py %*
if errorlevel 1 if "%~1"=="" pause
exit /b %errorlevel%
