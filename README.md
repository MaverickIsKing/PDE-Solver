# PDE-Solver

Paint directly on a 3D Gaussian model with **Walk on Probes (WoP)**. Drag over a wing to add a stripe, then rotate the plane to see the stripe stay on its surface. The solver runs on CPU threads using a work queue based on [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer).

![Original plane and two red wing stripes painted in the WoP editor](docs/brush-plane.png)

## Try it

Launch **PDESolver** in a terminal without arguments. **Press Enter twice** for the plane. For the studio part, enter **4** and accept **edit**. You can also paste the path to a trained 3DGS PLY. Both bundled examples run offline from fitted PLYs.

| Control | Action |
| --- | --- |
| Drag on the right | Paint on the visible surface. Scroll there to resize the brush. |
| Drag on the left | Orbit both views. Scroll there to zoom. **C** resets the camera. |
| **1–4** or a swatch | Choose red, blue, gold or green. |
| **Z** | Undo a whole stroke. The editor remembers the last 16. |
| **Esc** | Finish editing. **Enter** skips saving. **Y** saves a BMP of the current view and a recolored PLY. |

## Why local edits are fast

Each brush movement changes the input colors. WoP starts walks only at splats under the brush, reuses estimates between nearby walks and updates the affected image tiles. The top bar shows the number of selected splats and the last solve time.

| Model | Splats per update | WoP solve | Full-graph PCG solve | WoP including selection and redraw |
| --- | ---: | ---: | ---: | ---: |
| Studio part | 123–289 of 89,729 | **1.23 ms** | 4.92 ms | 1.32 ms |
| Propeller plane | 44–423 of 89,913 | **0.55 ms** | 1.72 ms | 0.67 ms |

Medians on an Apple M1 with six CPU workers. Both solvers met the same RGB error limit of 2/255. The graph and camera were ready before timing. This advantage applies to small edits against a full-graph solve. [Benchmark, assumptions and reproducible strokes](docs/WalkOnProbes.md)

## Build

**Windows with CMake Tools** — Open this folder. Select **vs2022** with **vs2022-release** or **vs2026** with **vs2026-release**. Build and run **PDESolver** in a terminal. Use CMake 3.21+ for VS 2022 or 4.2+ for VS 2026.

**macOS and Linux** — Use CMake 3.16+, C++17 and a C compiler. The [MiniFB preview](minifb/README.md) needs a desktop. Its default Linux backend uses X11 and OpenGL development packages.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
./build/PDESolver
```

The default build produces one application. Keep its `scenes` folder beside it. To collect the executable, data and licenses, use `cmake --install build --config Release --prefix out/package`. Substitute your configured build directory on Windows. Set `BUILD_PDE_PREVIEW=OFF` for headless runs.

Tests and measurements live in the optional **verify** preset. With CMake 3.21+ run `cmake --preset verify`, `cmake --build --preset verify`, then `ctest --preset verify`.

## Other PDE examples

Choose **1** for Spot, **2** for the cube or **3** for Blub to open the [mesh and heat problems](docs/Examples.md). The [Gaussian guide](docs/Gaussian.md) covers diffusion, volume fields and restoration. Choose **11** on the plane or studio part for the [six-camera validation](docs/Comparison.md).

See the [method notes](docs/Method.md) and [asset and dependency credits](docs/Examples.md#where-the-extension-lives). The studio example uses [T-LESS under CC BY 4.0](scenes/mesh/studio/README.md).
