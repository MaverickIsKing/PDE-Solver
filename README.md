# PDE-Solver · Walk on Probes for Gaussian editing

**How many Gaussian color estimates can use one trajectory?** At 128 paths per splat, a shared trajectory contributed to **9.33 estimates on the plane** and **8.18 on the studio part** on average. The experiment compares independent graph walks, two-site probe walks and the same probe paths shared across estimates.

![Measured RGB error against CPU solve time for three estimators and two scenes](docs/error-time.svg)

Sharing cut median paired RGB error by **54% on the plane** and **50% on the studio part** relative to unshared probes. It cost more time at the same path count and used more memory. At similar median errors, 128 shared paths took 0.91 and 0.53 ms per edit, compared with 2.53 and 1.52 ms for 512 unshared probe paths. These are six-worker CPU solver measurements on an Apple M1.

[Study, equations and limitations](docs/WalkOnProbes.md) · [Raw paired measurements](docs/brush-timings.csv) · [Graph solver](source/GaussianRGB.cpp)

## Try an edit

Run **PDESolver** in a terminal with no arguments. Press **Enter** for the plane, type **2** for the studio part, or paste a Gaussian PLY path. **S** changes the CPU worker and walk counts. Blank answers accept the defaults.

![The WoP editor adds red stripes to the plane and shows path sharing for the last dab](docs/brush-plane.png)

| Control | Effect |
| --- | --- |
| Drag on the right | Paint the visible splats. Scroll there to change the radius. |
| **1–4** or a swatch | Choose a paint color. |
| **I** | Inspect the last dab. The top bar shows mean estimates per path, the percentage reaching multiple estimates and solver buffer size. Press again to return. |
| **E** | Toggle the eraser. Each stroke selects one visible layer. Hold **Shift** when starting a drag to erase centers at every depth. |
| **Z** | Undo one whole stroke, including deletions. The editor retains the latest 16 strokes. |
| Drag on the left | Orbit both views. Scroll to zoom. **U** cycles the up axis and **C** resets the view. |
| **M** | Toggle a simulated flat mirror below the model. Edits update its reflection. |
| **Esc** | Finish. Press **Enter** to skip saving or **Y** for a new BMP and edited PLY. |

The editor keeps the original on the left. Paint changes the constant color coefficients of the selected splats. Erasing removes entire records from the saved PLY. There is no inpainting. If no active splats remain, only a bitmap can be saved. Existing files are protected.

## Build offline

Open this folder in CMake Tools on Windows. Choose **vs2022** or **vs2026**, select a Release build, then run **PDESolver**. The command-line equivalent with Visual Studio 2022 is

```powershell
cmake --preset vs2022
cmake --build --preset vs2022-release
.\build\vs2022\Release\PDESolver.exe
```

With a single-configuration generator on macOS or Linux, use

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
./build/PDESolver
```

Use C++17 and CMake 3.16 or newer. Presets require CMake 3.21 or newer and the matching generator. The repository includes GLM, MiniFB, the font and [both fitted models](scenes/README.md). The normal build produces one application. There is no download, training or GPU requirement. For machines without a window system, configure with `-DBUILD_PDE_PREVIEW=OFF`. Run `PDESolver --help` for repeatable single edits.

## Reproduce the experiment

```sh
cmake --preset verify
cmake --build --preset verify --parallel
ctest --preset verify
cmake --build --preset verify --target compare_brush
```

The study prints the paired results and writes `build/verify/brush-timings.csv`. The optional `scale_brush` target runs a separate ten-million-splat stress test. The camera and dynamic CPU work queue follow [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer). The graph adaptation draws on [Huang et al.](https://t7imal.github.io/projects/2026wop/) and [GaussPDE](https://arxiv.org/abs/2609.27264).
