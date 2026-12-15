# PDE-Solver

This project extends [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer) with a CPU solver for Laplace and Poisson equations. The renderer and solver share `SceneObject`, `Primitive`, `Triangle`, the OBJ loader and the BVH. You can use a closed mesh from an existing scene directly, including its translation, rotation and scale.

| Program | Entry point | What it does |
| --- | --- | --- |
| `MaverickRenderer` | [main.cpp](source/main.cpp) | Path traces the [Cornell box](scenes/scene19_2.xml) in a live MiniFB window. |
| `PDESolver` | [PDEMain.cpp](source/PDEMain.cpp) | Estimates a scalar field inside a triangle mesh and writes a BMP slice and a CSV of samples. |

## Build and run

Use CMake 3.16 or newer, a C++17 compiler and a C compiler for MiniFB. The preview needs a desktop display. On Linux the default MiniFB backend uses X11 and OpenGL development packages. See the [MiniFB platform notes](minifb/README.md).

```sh
git clone git@github.com:MaverickIsKing/PDE-Solver.git
cd PDE-Solver
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
(cd build && ctest --output-on-failure)
```

Run either program from the repository root on macOS or Linux.

```sh
./build/MaverickRenderer
./build/PDESolver --method wop --case harmonic --walks 32 --seed 1 --out results/spot
```

For a solver-only build on a machine without window libraries, use a separate build directory.

```sh
cmake -S . -B build/headless -DBUILD_RENDERER=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build/headless --parallel
(cd build/headless && ctest --output-on-failure)
./build/headless/PDESolver --mesh scenes/mesh/cube.obj --method wos --case poisson --size 64 --out results/cube
```

### Windows with Visual Studio 2026

Install the Desktop development with C++ workload, x64 tools, a Windows SDK and CMake 4.2 or newer. From a Developer PowerShell in the repository root, run the included script.

```powershell
.\windows.cmd
```

The script builds both programs, runs CTest and writes `results\cpu-probes` and `results\cpu-spheres` as BMP and CSV pairs. Start the preview separately, or run another solver experiment.

```powershell
.\build\vs2026\Release\MaverickRenderer.exe
.\build\vs2026\Release\PDESolver.exe --method wop --case poisson --out results\spot-poisson
```

To open the generated solution, run `cmake --open build\vs2026` and select **MaverickRenderer** or **PDESolver** as the startup project.

## Render a scene

The default scene uses 1920 × 1080 pixels and 100 samples per pixel. The MiniFB window fills in as worker threads finish pixels. To change resolution, depth limits or samples, edit the `Renderer` constructor in [main.cpp](source/main.cpp) and rebuild.

Pass a different XML file to change scenes without recompiling.

```sh
./build/MaverickRenderer scenes/scene01.xml
```

[SceneLoader.cpp](source/SceneLoader.cpp) resolves meshes under `mesh/` and textures under `texture/` relative to the XML file. [Renderer.cpp](source/Renderer.cpp) uses the camera, materials, lights and nearest ray intersections to estimate radiance.

## Solve a field

The solver uses Dirichlet boundary values and a constant source. The three built-in cases have exact solutions for error checks. The CLI uses the original mesh coordinates, so the default [Spot mesh](scenes/mesh/spot_smooth.obj) is untransformed. Each query lies on one YZ slice, but the random walks move throughout the 3D interior.

| Option | Default | Meaning |
| --- | --- | --- |
| `--mesh FILE` | Spot | Closed OBJ with shared position indices. Normals, materials and UVs are optional. |
| `--method wop` or `wos` | `wop` | Walk on Probes shares samples across queries. Walk on Spheres starts at each query. |
| `--case` | `harmonic` | `harmonic` solves Laplace, `poisson` uses source 3 and `constant` checks a uniform field of 1. |
| `--size` | 128 | Square image width from 2 to 2048. |
| `--slice` | Bounding box midpoint | X coordinate in mesh units. |
| `--walks` | 32 | Paths per probe for WoP or per interior query for WoS. |
| `--seed` | 1 | Unsigned 64-bit seed for the solver's own sampler. |
| `--epsilon` | 0.0005 | Distance to the surface at which a walk projects to the nearest boundary point. |
| `--out` | `field` | Output prefix. The solver creates parent directories as needed. |

The BMP maps the estimated field to blue, teal and yellow. Each image scales independently. Exterior pixels are black. For numerical comparisons, use the CSV columns `exact`, `estimate` and `error` (estimate minus exact). For WoP, `starts_only` reconstructs the same queries using only the launch sample from each path.

![Exact field on Spot and absolute error from the same paths with and without intermediate exits](docs/spot-comparison.png)

The harmonic example above uses 5,928 interior queries, 644 probes and 20,608 paths. At seed 1, reusing 28,147 intermediate exits reduced root mean square error (RMSE) from 0.010438 to 0.005165. The two error panels use the same scale. Reused exits are correlated with the paths that produced them.

These are the mean errors across [16 paired seeds per problem](docs/spot-errors.csv) on Apple Silicon, using the renderer's float vertices and double-precision walks.

| Problem | Starts only | With reuse |
| --- | ---: | ---: |
| Harmonic | 0.00965 | 0.00546 |
| Poisson | 0.01080 | 0.00620 |

Both estimates use WoP. To compare WoP and WoS, match total path count or elapsed time. The two methods interpret `--walks` differently.

## Use the solver from renderer code

Link the `Walks` CMake target. Pass a closed `SceneObject` to `PDESolver` and keep that object alive while the solver uses its triangles. The [scene integration test](tests/TestScene.cpp) takes Spot directly from the XML scene. This smaller example creates a cube with the same mesh loader.

```cpp
#include "PDESolver.h"

int main()
{
    SceneObject cube(Vector3f(0), Vector3f(0), 1.0f);
    cube.CreatePrimitivesFromMesh("scenes/mesh/cube.obj", true);
    PDESolver solver(cube);

    // The boundary value z extends harmonically to the entire cube.
    PDESolver::Problem problem{[](const Vector3d& p) { return p.z; }};
    PDESolver::Options options;
    options.method = PDESolver::WALK_ON_SPHERES;
    options.walks = 4096;
    auto result = solver.Solve(problem, {{0, 0, 0}, {0, 0, 0.5}}, options);
    for (double value : result.values)
        std::cout << value << '\n'; // Estimates of 0 and 0.5.
}
```

The `true` argument checks that two faces share each edge. Rendering still accepts open surfaces. For an existing scene object, choose a closed triangle mesh yourself. The loader does not detect self-intersections. A mixed scene containing lights, disks and spheres is unsuitable as a single PDE boundary.

## Where the extension lives

| Source | Role |
| --- | --- |
| [SceneObject.cpp](source/SceneObject.cpp), [Triangle.cpp](source/Triangle.cpp) | Load and transform the same triangles for both programs. The added methods check boundary faces, project points and count crossings. |
| [BVH.cpp](source/BVH.cpp) | The renderer uses `RayIntersect`. The solver uses `Contains` and `ClosestPoint` on a tree built from one object's primitives. |
| [PDESolver.cpp](source/PDESolver.cpp) | Classify queries, place probes, trace walks, accumulate moments and reconstruct the field. |
| [PDESampler.h](source/PDESampler.h) | Sample centered and off-center sphere exits reproducibly. |
| [TestSolver.cpp](tests/TestSolver.cpp), [TestScene.cpp](tests/TestScene.cpp) | Check geometry, analytic solutions, random sampling and reuse of a transformed scene object. |

The [method guide](docs/Method.md) gives the equations, estimator and sources of bias. The solver uses a degree-two expansion inspired by [Huang, Zhu, Fang and Liu](https://t7imal.github.io/projects/2026wop/). It supports constant-source Poisson and Laplace problems with prescribed boundary values.

The original renderer credits the [FortuneRenderer course implementation](https://github.com/woyaofacai/FortuneRenderer). Bundled dependencies include [GLM](glm/copying.txt), [MiniFB](minifb/LICENSE), [tinyobjloader](source/tiny_obj_loader.h), [tinyxml2](source/tinyxml2.h) and [stb_image](source/stb_image.h).
