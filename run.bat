@echo off
rem Convenience runner for the optimized build. Examples:
rem   run.bat convergence
rem   run.bat run cases\c5_dual_source.cfg --out-json results\c5.json
rem   run.bat version
setlocal
if "%~1"=="" (
  echo usage: run.bat ^<convergence^|run ^<cfg^> [...]^|version^>
  exit /b 1
)
build\heat_solver.exe %*
exit /b %ERRORLEVEL%
