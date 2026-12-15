# PDE-Solver

PDE-Solver estimates solutions to Laplace and constant-source Poisson equations inside closed 3D triangle meshes with prescribed boundary values. The C++17 library accepts individual query points. The command-line tool samples a slice, writes a BMP image and a CSV file, and reports the root mean square error (RMSE) against an analytic solution.

| Method | CLI flag | How the solver spends `--walks` |
| --- | --- | --- |
| Walk on Probes (default) | `--method wop` | Launches paths per probe and reuses intermediate exits across nearby queries. |
| Walk on Spheres | `--method wos` | Launches independent paths at each interior query. |

Both methods have a CPU implementation and an optional CUDA implementation. The [Spot benchmarks](docs/spot-errors.csv) were measured on an Apple Silicon CPU. The Visual Studio 2026 presets and CUDA device runs still need verification on Windows with an NVIDIA GPU.

![Spot harmonic reference and absolute errors at the same path budget](docs/spot-comparison.png)

The two error maps use the same 20,608 paths and color scale. Reusing intermediate exits reduced RMSE from 0.01048 to 0.00506 in this run. [How to interpret the comparison](#reading-the-results)

## Quick start on macOS or Linux

Use CMake 3.16 or newer and a C++17 compiler. The default build runs on the CPU. The repository includes the example meshes and C++ dependencies.

```sh
git clone https://github.com/MaverickIsKing/PDE-Solver.git
cd PDE-Solver
cmake -S . -B build/cpu -DCMAKE_BUILD_TYPE=Release
cmake --build build/cpu --parallel
(cd build/cpu && ctest --output-on-failure)
./build/cpu/PDESolver --backend cpu --method wop --case harmonic --seed 1 --out results/spot
```

Open `results/spot.bmp` for the estimated field. The columns `exact`, `starts_only` and `estimate` in `results/spot.csv` give the data behind the comparison above. Run `./build/cpu/PDESolver --help` for the full list of options.

## Windows with Visual Studio 2026

Install the **Desktop development with C++** workload, the x64 MSVC tools, a Windows SDK and [CMake 4.2 or newer](https://cmake.org/cmake/help/latest/generator/Visual%20Studio%2018%202026.html). For CUDA, use an NVIDIA driver, a supported GPU and a [CUDA Toolkit with Visual Studio 2026 integration](https://docs.nvidia.com/cuda/cuda-installation-guide-microsoft-windows/index.html). Check your installed toolkit's compiler table. A working `nvidia-smi` alone does not install `nvcc` or MSBuild integration.

Clone the repository into a short path such as `C:\dev\PDE-Solver`. In a VS 2026 Developer PowerShell at the project root, choose the CPU or CUDA build.

```powershell
.\windows.cmd cpu
.\windows.cmd cuda  # Requires the CUDA toolkit and an NVIDIA GPU
```

Each command builds an x64 Release version of the solver, runs CTest, and solves two examples. Open `results\cuda-probes.bmp` and `results\cuda-spheres.bmp` or the corresponding `cpu-` files. The first example solves Laplace's equation with path reuse. The second solves Poisson's equation with ordinary sphere walks. Each command replaces its own four sample outputs.

### Build manually or debug in Visual Studio

```powershell
cmake --version
nvcc --version
cmake --preset vs2026-cuda
cmake --build --preset vs2026-cuda-release --parallel
ctest --preset vs2026-cuda-release
cmake --open build\vs2026-cuda
```

For CPU-only builds, skip the `nvcc` check and replace `vs2026-cuda` with `vs2026` throughout. In Visual Studio select **Release** and **x64**, set **PDESolver** as the startup project, then start debugging. The build copies Spot next to the executable under `meshes`. By default F5 writes `field.csv` and `field.bmp` in the executable directory.

The CUDA preset uses `CMAKE_CUDA_ARCHITECTURES=native`. Configure on the target GPU machine, or override this cache entry with a supported architecture for the target GPU. If CMake cannot find a CUDA toolset, verify that the CUDA installation includes the Visual Studio integration for the installed version. The CPU build has no CUDA dependency.

## Run an experiment

```powershell
$exe = ".\build\vs2026-cuda\Release\PDESolver.exe"
& $exe --help
& $exe --method wop --backend cuda --size 128 --walks 32 --seed 1 --out results\reuse
& $exe --method wop --backend cpu  --size 128 --walks 32 --seed 1 --out results\cpu
& $exe --method wos --backend cuda --case poisson --size 128 --walks 32 --out results\poisson
& $exe --mesh .\meshes\cube.obj --case constant --slice 0 --out results\cube
```

| Option | Default | Meaning |
| --- | --- | --- |
| `--backend` | `auto` | Uses CUDA when built and available. `cpu` and `cuda` select explicitly. An explicit CUDA request fails if unavailable. |
| `--method` | `wop` | `wop` uses probe caches. `wos` starts at each query. |
| `--case` | `harmonic` | Also `poisson` or `constant`. All three have exact solutions for error checks. |
| `--mesh` | Spot | Watertight, non-self-intersecting OBJ in object coordinates. |
| `--size` / `--slice` | 128 / box midpoint | Square YZ image, at the specified X coordinate. Supported sizes are 2 through 2048. |
| `--walks` / `--seed` | 32 / 1 | Positive walk count and an unsigned 64-bit seed. |
| `--epsilon` | 0.0005 | Distance in mesh units for the final nearest-boundary projection. Adjust for mesh scale. |
| `--out` | `field` | Output prefix. Its parent directories are created as needed. |

## Reading the results

The image shows a single YZ slice. The walks move through the full 3D domain. The BMP displays exterior pixels in black and maps the field range from blue through teal to yellow. Each BMP scales independently. Use the CSV for quantitative comparisons. It records pixel and object coordinates, the analytic reference, estimate and signed error (estimate minus reference) for each interior pixel.

For WoP, the additional `starts_only` column uses the **same paths** and the same local reconstruction, keeping only the launch sample for each trajectory. Compare its RMSE with the estimate that also uses intermediate exits. These exits are correlated. Counts of reused exits cannot be added to independent path counts when estimating uncertainty.

The CPU quick start uses Spot at $x=0$, a 128 × 128 grid, 32 walks per probe and seed 1. In the recorded run, 5,928 queries used 644 probes and 20,608 launched paths. The solver reused 28,189 intermediate exits.

Across [16 paired seeds](docs/spot-errors.csv) on the same slice, both estimators used the same launched walks within each seed.

| Problem | Mean RMSE using starts only | Mean RMSE with reuse |
| --- | ---: | ---: |
| Harmonic | 0.00966 | 0.00549 |
| Poisson | 0.01075 | 0.00627 |

These results compare two WoP estimates. To compare WoS with WoP, match elapsed time or total path counts because `--walks` sets a different budget for each method.

## Mathematical scope

The code solves

$$
-\Delta u=f\quad\text{in }\Omega\subset\mathbb R^3,\qquad
u|_{\partial\Omega}=g
$$

for a constant source $f$ and prescribed boundary values $g$. Write $h(x,y,z)=0.45+0.32z+0.25(y^2-x^2)$. The built-in solutions are $h$, $h-\lVert x\rVert^2/2$ and $1$, with sources $0,3,0$ respectively. Only boundary projections use the prescribed value inside a walk. The command-line tool also evaluates the known solution in the interior to report errors.

[The mathematical guide](docs/Method.md) gives the exit density, derives the estimator and suggests experiments. This implementation uses an adaptive cover of the supplied points and a degree-two spherical harmonic expansion. It implements a subset of [Huang, Zhu, Fang and Liu's probe method](https://t7imal.github.io/projects/2026wop/). Mixed Neumann conditions, screened Poisson and variable sources are outside the current scope. Boundary projection, self-normalization, same-sample centering and harmonic truncation can introduce bias.

## Use as a C++ library

Link the `Walks` target for arbitrary boundary callbacks and query points. The BVH owns the mesh and may be reused across solves. This example uses points inside the bundled cube.

```cpp
#include "BVH.h"
#include "Solver.h"

const BVH domain = BVH::fromObj("meshes/cube.obj");
const pde::Problem problem{[](const pde::Point& p) { return p.z; }, 0.0};
pde::Options opts;
opts.method = pde::Method::Spheres;
opts.walks = 4096;
const auto field = pde::solve(domain, problem, {{0,0,0}, {0,0,0.5}}, opts);
// The two exact values are 0 and 0.5.
```

The `CudaWalks` target exposes `pde::solveCuda` for the three built-in fields. Arbitrary host callbacks cannot execute on a GPU. To add a device-compatible case, extend [Benchmarks.h](pde/Benchmarks.h), parsing in [main.cpp](pde/main.cpp), and both test suites.

## Code map

| Location | Role |
| --- | --- |
| [Mesh.cpp](geometry/Mesh.cpp) | The PDE loader checks edge incidences and validates triangles. Normals, materials and UVs are optional. Weld duplicate position indices first. Self-intersections require a separate check. |
| [BVH.cpp](geometry/BVH.cpp), [FlatBoundary.h](geometry/FlatBoundary.h) | Nearest point, interior parity and a flattened tree with subtree skip indices for device walks. |
| [Solver.cpp](pde/Solver.cpp), [Probes.h](pde/Probes.h), [Sampling.h](pde/Sampling.h) | CPU walks, shared placement, harmonic moments, reconstruction and inverse-CDF sampling. |
| [CudaWalks.cpp](cuda/CudaWalks.cpp), [WalkKernel.cu](cuda/WalkKernel.cu), [ProbeKernel.h](cuda/ProbeKernel.h) | Optional CUDA library. The GPU generates walks with one Philox subsequence per path. The host accumulates the samples and reconstructs the field. Long probe paths replay with more storage. |
| [TestSolver.cpp](tests/TestSolver.cpp), [TestCuda.cpp](tests/TestCuda.cpp) | Cube geometry, analytic fields, seeds, boundary projection, stackless traversal, probe replay and CPU/GPU comparisons. |

CPU and GPU use different random generators. Compare numerical errors across backends. A step limit of 10,000 causes a diagnostic if reached. The CUDA test skips when there is no device. Initialization errors fail the test. The explicit CUDA examples in `windows.cmd` also require a working GPU.

## Credits and dependencies

The repository includes [GLM](third_party/glm/copying.txt) and [tinyobjloader](third_party/tinyobjloader/tiny_obj_loader.h) with their license notices. See [geometry and mesh credits](docs/Method.md#geometry-and-mesh-credits) for the origins of the BVH and example meshes.
