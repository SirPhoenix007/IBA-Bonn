@echo off
rem Run atomic_transitions.py for one atom and a list of shells that get filled.
rem Usage:   run_shells.bat ATOM WORKDIR SHELL [SHELL ...] [-- PROGRAM OPTIONS]
rem Example: run_shells.bat Au C:\atomic_results K L2 L3 -- --orbitals final-hole
rem Set PYTHON to use a particular interpreter.
setlocal

rem Must be read before any "shift", which would also move %0.
set "PROGRAM=%~dp0atomic_transitions.py"
if "%~3"=="" goto usage
set "ATOM=%~1"
set "WORKDIR=%~2"
rem A trailing backslash would swallow the closing quote.
if "%WORKDIR:~-1%"=="\" set "WORKDIR=%WORKDIR%."
shift
shift

set "SHELLS="
set "OPTIONS="
:shells
if "%~1"=="" goto run
if "%~1"=="--" goto skipdashes
set "OK="
for %%S in (K L1 L2 L3 M1 M2 M3 M4 M5) do if /i "%~1"=="%%S" set "OK=%%S"
if not defined OK goto badshell
set "SHELLS=%SHELLS% %OK%"
shift
goto shells

:skipdashes
shift
:options
if "%~1"=="" goto run
set OPTIONS=%OPTIONS% %1
shift
goto options

:run
if not defined SHELLS goto usage
if not defined PYTHON set "PYTHON=py"
if not exist "%PROGRAM%" goto noprogram
set "FAILED=0"
set "SUMMARY="
for %%S in (%SHELLS%) do call :one %%S
echo.
echo === Summary for %ATOM% ===
for %%R in (%SUMMARY%) do echo %%~R
if not "%FAILED%"=="0" exit /b 1
exit /b 0

:one
echo === %ATOM% %1 ===
"%PYTHON%" "%PROGRAM%" %ATOM% %1 --workdir "%WORKDIR%" %OPTIONS%
if errorlevel 1 goto onefailed
set SUMMARY=%SUMMARY% "%1 ok"
exit /b 0
:onefailed
set /a FAILED+=1
set SUMMARY=%SUMMARY% "%1 FAILED"
exit /b 0

:badshell
echo error: unknown shell "%~1" (use K, L1-L3, M1-M5)
exit /b 2
:noprogram
echo error: program not found: "%PROGRAM%"
exit /b 2
:usage
echo Usage: run_shells.bat ATOM WORKDIR SHELL [SHELL ...] [-- PROGRAM OPTIONS]
exit /b 2
