@echo off
REM Build script for FLIES using fpm on Windows
REM Usage: build_fpm.bat [profile]
REM Example: build_fpm.bat release
REM          build_fpm.bat debug

setlocal

set PROFILE=%1
if "%PROFILE%"=="" set PROFILE=release

echo ==========================================
echo Building FLIES with fpm on Windows
echo Profile: %PROFILE%
echo Compiler: Intel ifx (required for Windows)
echo ==========================================
echo.

REM Check if Intel oneAPI is initialized
where ifx >nul 2>nul
if %ERRORLEVEL% NEQ 0 (
    echo Error: Intel ifx compiler not found in PATH
    echo Please run: "C:\Program Files (x86)\Intel\oneAPI\setvars.bat"
    exit /b 1
)

REM Build with appropriate profile
if /i "%PROFILE%"=="release" (
    echo Building with release profile...
    fpm build --profile ifx-windows
) else if /i "%PROFILE%"=="debug" (
    echo Building with debug profile...
    fpm build --profile debug --compiler ifx
) else (
    echo Error: Unknown profile: %PROFILE%
    echo Supported profiles: release, debug
    exit /b 1
)

if %ERRORLEVEL% NEQ 0 (
    echo.
    echo ==========================================
    echo Build failed!
    echo ==========================================
    exit /b 1
)

echo.
echo ==========================================
echo Build completed successfully!
echo ==========================================
echo.
echo To run examples:
echo   fpm run --example example_Bezier --profile ifx-windows
echo   fpm run --example example_BSpline --profile ifx-windows
echo   fpm run --example example_surface --profile ifx-windows
echo   fpm run --example example_intersection --profile ifx-windows
echo   fpm run --example example_blend_curve --profile ifx-windows
echo   fpm run --example example_cs_intersection --profile ifx-windows
echo.

endlocal
