@echo off
setlocal
rem Build both CPU programs. The tests load the scene without opening the preview.
pushd "%~dp0" || exit /b 1
if /I not "%~1"=="cpu" if not "%~1"=="" (
    echo Usage: windows.cmd [cpu]
    popd
    exit /b 2
)
cmake --preset vs2026 || goto :failed
cmake --build --preset vs2026-release --parallel || goto :failed
ctest --preset vs2026-release || goto :failed

rem Write both field estimates. Start the interactive renderer separately.
set "solver=build\vs2026\Release\PDESolver.exe"
"%solver%" --method wop --case harmonic --out results\cpu-probes || goto :failed
"%solver%" --method wos --case poisson --size 64 --walks 32 --out results\cpu-spheres || goto :failed
echo Open results\cpu-probes.bmp and results\cpu-spheres.bmp to compare fields.
echo Run build\vs2026\Release\MaverickRenderer.exe for the original preview.
popd
exit /b 0

:failed
echo Build or validation failed. See the message above and README.md.
popd
exit /b 1
