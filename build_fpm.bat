@echo off
REM fpm wrapper for Windows; the only place where compiler flags are defined for fpm.
REM Usage: build_fpm.bat [compiler] [profile] [fpm command and arguments]
REM Example: build_fpm.bat gfortran release
REM          build_fpm.bat ifx debug run --example example_Bezier

setlocal

set "COMPILER=%~1"
if "%COMPILER%"=="" set "COMPILER=gfortran"
set "PROFILE=%~2"
if "%PROFILE%"=="" set "PROFILE=release"
shift
shift

if /i "%COMPILER%"=="gfortran" (
    set "FLAGS=-ffree-line-length-none -Wrealloc-lhs"
    set "LINK_ARGS="
) else if /i "%COMPILER%"=="ifx" (
    set "FLAGS=/extend-source /assume:realloc_lhs"
    set "LINK_ARGS=--link-flag /Qmkl"
) else (
    echo Error: Unknown compiler: %COMPILER% ^(supported: gfortran, ifx^)
    exit /b 1
)

if /i not "%PROFILE%"=="release" if /i not "%PROFILE%"=="debug" (
    echo Error: Unknown profile: %PROFILE% ^(supported: debug, release^)
    exit /b 1
)

set "ARGS="
:collect
if "%~1"=="" goto run
set "ARGS=%ARGS% %1"
shift
goto collect

:run
if "%ARGS%"=="" set "ARGS= build"

where %COMPILER% >nul 2>nul
if %ERRORLEVEL% NEQ 0 (
    echo Error: %COMPILER% not found in PATH
    if /i "%COMPILER%"=="ifx" echo Please run: "C:\Program Files ^(x86^)\Intel\oneAPI\setvars.bat"
    exit /b 1
)

echo fpm%ARGS% ^| compiler: %COMPILER% ^| profile: %PROFILE%
fpm%ARGS% --compiler %COMPILER% --profile %PROFILE% --flag "%FLAGS%" %LINK_ARGS%
exit /b %ERRORLEVEL%
