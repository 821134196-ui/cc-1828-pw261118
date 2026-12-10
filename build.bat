@echo off
rem Build the heat solver with the locally installed MSVC Build Tools.
rem Run from the project root (this file's directory).
setlocal
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
if errorlevel 1 exit /b 1
if not exist build mkdir build
cl /nologo /std:c++20 /EHsc /O2 /W3 /DNOMINMAX /D_CRT_SECURE_NO_WARNINGS ^
   src\main.cpp src\heat_solver.cpp ^
   /Fe:build\heat_solver.exe /Fo:build\ /link psapi.lib
set RC=%ERRORLEVEL%
if %RC%==0 echo BUILD OK: build\heat_solver.exe
exit /b %RC%
