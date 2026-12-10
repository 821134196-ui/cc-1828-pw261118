@echo off
rem One-click: build (release), generate cases, run full acceptance.
rem Uses the locally installed MSVC Build Tools; no network / Docker / WSL.
setlocal
cd /d "%~dp0"
call build.bat
if errorlevel 1 exit /b 1
python tools\gen_cases.py
if errorlevel 1 exit /b 1
python tools\run_acceptance.py
exit /b %ERRORLEVEL%
