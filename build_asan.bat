@echo off
rem Optional AddressSanitizer build (MSVC). Requires the ASan runtime shipped
rem with the local Build Tools; if it is unavailable the build fails here and
rem the normal build.bat remains the supported path.
setlocal
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
if errorlevel 1 exit /b 1
if not exist build_asan mkdir build_asan
cl /nologo /std:c++20 /EHsc /Zi /fsanitize=address /W3 /DNOMINMAX /D_CRT_SECURE_NO_WARNINGS ^
   src\main.cpp src\heat_solver.cpp ^
   /Fe:build_asan\heat_solver_asan.exe /Fo:build_asan\ /link psapi.lib
set RC=%ERRORLEVEL%
if %RC%==0 echo ASAN BUILD OK: build_asan\heat_solver_asan.exe
exit /b %RC%
