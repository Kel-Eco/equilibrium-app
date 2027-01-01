@echo off
rem Launches the Equilibrium beaker app. Keep this file in the same folder as app.py.
rem First run installs the required packages; later runs start straight away.
cd /d "%~dp0"
title KelEco Equilibrium Beaker

where py >nul 2>nul
if errorlevel 1 (
    echo Python was not found. Install Python from python.org and tick "Add python.exe to PATH" or keep the py launcher.
    pause
    exit /b 1
)

py -c "import streamlit, numpy, scipy, pandas" >nul 2>nul
if errorlevel 1 (
    echo Installing required packages, one moment...
    py -m pip install -r requirements.txt
    if errorlevel 1 (
        echo Package install failed. Check your internet connection and try again.
        pause
        exit /b 1
    )
)

echo Starting the app. A browser tab will open; close this window to stop it.
py -m streamlit run app.py
if errorlevel 1 pause
