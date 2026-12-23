@echo off
rem Sets up one virtual environment, .venv, in the folder that holds BEDMAP and BEDROCK side by side, with the
rem packages of both; their starters (BEDMAP.bat, BEDROCK.bat) find it there.  Run it again to update the packages.
rem Not needed with your own environment or a Python chosen in the window.
cd /d "%~dp0.."
set "PY="
py -3 -c "import sys; sys.exit(sys.version_info < (3, 11))" >nul 2>nul && set "PY=py -3"
if not defined PY python -c "import sys; sys.exit(sys.version_info < (3, 11))" >nul 2>nul && set "PY=python"
if not defined PY (
    echo No Python 3.11 or newer was found. Install it from https://www.python.org/downloads/ and run this again.
    pause
    exit /b 1
)
%PY% -c "import tkinter" >nul 2>nul
if errorlevel 1 (
    echo This Python has no tkinter, which the windows need. Install Python again from python.org with
    echo "tcl/tk and IDLE" ticked, and run this again.
    pause
    exit /b 1
)
set "MADE="
if not exist ".venv\Scripts\python.exe" (
    if not exist ".venv" set "MADE=1"
    echo Creating the virtual environment %CD%\.venv
    %PY% -m venv .venv
    if errorlevel 1 (
        if defined MADE if exist ".venv" rmdir /s /q ".venv"
        pause
        exit /b 1
    )
)
set "FOUND="
for /d %%d in (*) do (
    if exist "%%d\requirements.txt" if exist "%%d\BEDMAP.bat" call :install "%%d" || exit /b 1
    if exist "%%d\requirements.txt" if exist "%%d\BEDROCK.bat" call :install "%%d" || exit /b 1
)
if not defined FOUND (
    echo Neither BEDMAP nor BEDROCK was found in %CD%.
    pause
    exit /b 1
)
echo.
echo Done: %CD%\.venv. Double-click BEDMAP.bat or BEDROCK.bat to open the window.
pause
exit /b 0

:install
echo.
echo Installing the packages of %~1 (needs the internet; a few minutes the first time)
".venv\Scripts\python.exe" -m pip install --disable-pip-version-check -r "%~1\requirements.txt"
if errorlevel 1 (
    echo The packages could not be installed; see the messages above. Without the internet, or behind a proxy
    echo that blocks pip, install them by hand as the README describes.
    if defined MADE (
        echo The new .venv is removed again.
        rmdir /s /q ".venv"
    )
    pause
    exit /b 1
)
set "FOUND=1"
exit /b 0
