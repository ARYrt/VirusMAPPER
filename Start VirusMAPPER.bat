@echo off
rem Opens VirusMAPPERs window on Windows. Double-click it.
rem pushd and not cd: it can also enter a folder on a network share.
pushd "%~dp0"
rem Started from inside the ZIP, Windows unpacks this one file and nothing else.
if not exist "packaging\start.py" (
  echo First time here? Extract the ZIP before you start VirusMAPPER:
  echo right-click the ZIP, choose "Extract All", open the new folder
  echo and double-click "Start VirusMAPPER" there.
  if "%~1"=="" (
    powershell -NoProfile -Command "Add-Type -AssemblyName System.Windows.Forms; [void][System.Windows.Forms.MessageBox]::Show('First time here? The ZIP has to be extracted before VirusMAPPER can start.' + [Environment]::NewLine + [Environment]::NewLine + '1. Close this window and go back to the ZIP you downloaded.' + [Environment]::NewLine + '2. Right-click it and choose Extract All.' + [Environment]::NewLine + '3. Open the new folder and double-click Start VirusMAPPER.', 'VirusMAPPER 2.0', 'OK', 'Information')" || pause
  )
  popd
  exit /b 1
)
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
popd & exit /b %errorlevel%
