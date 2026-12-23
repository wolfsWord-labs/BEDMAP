@echo off
rem Opens the BEDMAP window without a console (pythonw); without pythonw, in this console.
rem Python: PYTHON when set, else the active virtual environment, else the one chosen in Settings (kept in
rem .config\bedmap\python in the home folder), else .venv here or one folder up, else venv here or one folder up (the
rem order of BEDMAP.sh), else the one on the PATH.  Further arguments go to the window (bedmap.py gui).
cd /d "%~dp0"
set "PY="
if defined PYTHON set "PY=%PYTHON%"
set "CHOSEN="
set "CHOSENFILE=%USERPROFILE%\.config\bedmap\python"
if defined XDG_CONFIG_HOME set "CHOSENFILE=%XDG_CONFIG_HOME%\bedmap\python"
rem The file is UTF-8 (a folder name may not be ASCII): read under code page 65001; the console gets its own back at the end.
set "OLDCP="
for /f "tokens=2 delims=:." %%p in ('chcp') do set "OLDCP=%%p"
if defined OLDCP set "OLDCP=%OLDCP: =%"
if exist "%CHOSENFILE%" chcp 65001 >nul
if exist "%CHOSENFILE%" set /p CHOSEN=<"%CHOSENFILE%"
if not defined PY if defined VIRTUAL_ENV if exist "%VIRTUAL_ENV%\Scripts\pythonw.exe" set "PY=%VIRTUAL_ENV%\Scripts\pythonw.exe"
if not defined PY if defined CHOSEN for %%c in ("%CHOSEN%") do if exist "%%~dpcpythonw.exe" set "PY=%%~dpcpythonw.exe"
if not defined PY for %%d in (.venv ..\.venv venv ..\venv) do if not defined PY if exist "%%d\Scripts\pythonw.exe" set "PY=%%d\Scripts\pythonw.exe"
if defined PY for %%c in ("%PY%") do set "PY=%%~fc"
if not defined PY goto onPath
if not exist "%PY%" goto noPython
rem The window needs Tk and pythonw shows no error, so the console Python beside it is asked first.
set "PYC=%PY:pythonw.exe=python.exe%"
"%PYC%" -c "import tkinter" >nul 2>nul
if errorlevel 1 goto noTk
start "" "%PY%" -X utf8 bedmap.py gui %*
goto end
:onPath
where pythonw >nul 2>nul
if errorlevel 1 goto console
python -c "import tkinter" >nul 2>nul
if errorlevel 1 goto noTk
start "" pythonw -X utf8 bedmap.py gui %*
goto end
:console
set "PYC=python"
where python >nul 2>nul
if errorlevel 1 set "PYC=py -3"
%PYC% -c "import tkinter" >nul 2>nul
if errorlevel 1 goto noTk
%PYC% -X utf8 bedmap.py gui %*
if errorlevel 1 pause
goto end
:noPython
echo No Python at %PY% (PYTHON or the one chosen in Settings).
pause
goto end
:noTk
echo This Python has no Tk (tkinter), which the BEDMAP window needs. Install Python again from python.org with
echo "tcl/tk and IDLE" ticked, or run the command line (python bedmap.py run ...), which needs no Tk.
pause
:end
if defined OLDCP chcp %OLDCP% >nul
