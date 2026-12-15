@echo off
setlocal
rem Build and validate from the project root even if this script is called elsewhere.
pushd "%~dp0" || exit /b 1
set "mode=cpu"
set "preset=vs2026"
if /I "%~1"=="cuda" (
    set "mode=cuda"
    set "preset=vs2026-cuda"
) else if /I not "%~1"=="cpu" if not "%~1"=="" (
    echo Usage: windows.cmd [cpu^|cuda]
    popd
    exit /b 2
)

where cmake >nul 2>&1 || (
    echo CMake 4.2 or newer is required. Open a VS 2026 Developer PowerShell and check PATH.
    goto :failed
)
cmake --preset %preset% || goto :failed
cmake --build --preset %preset%-release --parallel || goto :failed
ctest --preset %preset%-release || goto :failed

rem Explicit selection also checks for a real GPU when cuda was requested.
set "solver=build\%preset%\Release\PDESolver.exe"
"%solver%" --backend %mode% --method wop --case harmonic --out "results\%mode%-probes" || goto :failed
"%solver%" --backend %mode% --method wos --case poisson --size 64 --walks 32 --out "results\%mode%-spheres" || goto :failed
echo Open results\%mode%-probes.bmp and results\%mode%-spheres.bmp to view the two fields.
popd
exit /b 0

:failed
echo Build or validation failed. See the message above and README.md.
popd
exit /b 1
