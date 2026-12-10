@echo off
rem Run the AddressSanitizer build. vcvars64 puts the toolset bin directory
rem (containing clang_rt.asan_dynamic-x86_64.dll) on PATH so the runtime loads.
setlocal
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
rem NOTE: leak detection is not supported by MSVC ASan on Windows, so only
rem address/use-after-free/buffer checks are active here.
set ASAN_OPTIONS=abort_on_error=1
if "%~1"=="" (
  build_asan\heat_solver_asan.exe convergence
  echo ---
  build_asan\heat_solver_asan.exe run cases\c5_dual_source.cfg --out-json results\asan_c5.json
) else (
  build_asan\heat_solver_asan.exe %*
)
exit /b %ERRORLEVEL%
