@echo off
rem Double-click launcher for Windows. Uses Anaconda / Miniconda if found, otherwise the Python on PATH.
cd /d "%~dp0"
for %%D in ("%USERPROFILE%\anaconda3" "%USERPROFILE%\miniconda3" "%LOCALAPPDATA%\anaconda3" "%LOCALAPPDATA%\miniconda3" "%ProgramData%\anaconda3" "%ProgramData%\Anaconda3" "%ProgramData%\miniconda3") do (
  if exist "%%~D\Scripts\activate.bat" (
    call "%%~D\Scripts\activate.bat" "%%~D"
    python run_demo.py %*
    goto done
  )
)
where python >nul 2>nul
if %errorlevel%==0 (
  python run_demo.py %*
  goto done
)
where py >nul 2>nul
if %errorlevel%==0 (
  py run_demo.py %*
  goto done
)
echo Python was not found. Open "Anaconda Prompt", go to this folder and run:  python run_demo.py
:done
pause
