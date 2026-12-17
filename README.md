# PDE-Solver

This project extends [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer) with a CPU solver for Laplace and Poisson equations. The renderer and solver share `SceneObject`, `Primitive`, `Triangle`, the OBJ loader and the BVH. You can use a closed mesh from an existing scene directly, including its translation, rotation and scale.

| Program | Entry point | What it does |
| --- | --- | --- |
| `MaverickRenderer` | [main.cpp](source/main.cpp) | Path traces the [Cornell box](scenes/scene19_2.xml) in a live MiniFB window. |
| `PDESolver` | [PDEMain.cpp](source/PDEMain.cpp) | Guides you through the settings, estimates a scalar field inside a mesh and writes a BMP slice and a CSV of samples. |

## Build and run

### Windows with CMake Tools

1. Open the `PDE-Solver` folder containing `CMakeLists.txt`. With Visual Studio 2026 and CMake 4.2 or newer, select the `vs2026` configure preset and the `vs2026-release` build preset. You can also configure with your installed C++17 toolchain.
2. Build the project and select **PDESolver** as the launch target. Run it in a terminal that accepts keyboard input. Leave the launch arguments empty.
3. Press **Enter** at each of the nine prompts to run the Spot example, or type a different value at any prompt. The solver prints the full paths to the image and samples.

Select **MaverickRenderer** instead to open the original Cornell box preview. You can run the test suite through CTest.

### macOS and Linux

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
./build/PDESolver
```

For a solver-only build on a machine without window libraries, use a separate build directory.

```sh
cmake -S . -B build/headless -DBUILD_RENDERER=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build/headless --parallel
(cd build/headless && ctest --output-on-failure)
./build/headless/PDESolver
```

## Render a scene

The default scene uses 1920 × 1080 pixels and 100 samples per pixel. The MiniFB window fills in as worker threads finish pixels. To change resolution, depth limits or samples, edit the `Renderer` constructor in [main.cpp](source/main.cpp) and rebuild.

Pass a different XML file to change scenes without recompiling.

```sh
./build/MaverickRenderer scenes/scene01.xml
```

[SceneLoader.cpp](source/SceneLoader.cpp) resolves meshes under `mesh/` and textures under `texture/` relative to the XML file. [Renderer.cpp](source/Renderer.cpp) uses the camera, materials, lights and nearest ray intersections to estimate radiance.

## Solve a field interactively

Start `PDESolver` with no arguments. Each prompt explains the choice and shows the current default in brackets. **Enter** accepts the displayed value, **Q** quits, and invalid entries get another try. The solve begins after you choose the output prefix.

| Prompt | First run | How to choose |
| --- | --- | --- |
| Mesh | 1 · Spot | Choose `1` for [Spot](scenes/mesh/spot_smooth.obj), `2` for the cube or paste a closed OBJ file path. Paths may contain spaces. |
| Method | 1 · WoP | `1` shares samples across points with Walk on Probes. `2` starts independent walks at each point with Walk on Spheres. |
| Problem | 1 · Harmonic | `1` solves Laplace's equation, `2` solves Poisson with source 3, and `3` checks a constant solution of 1. |
| Image size | 128 | Width and height in pixels, from 2 to 2048. Larger images take longer. |
| Slice X | Mesh midpoint | Choose an X coordinate inside the displayed bounds or type `M` for the midpoint. The image is a YZ slice. Walks move in 3D. |
| Walks | 32 | Paths per probe for WoP or per interior point for WoS. Increasing this usually reduces noise. |
| Boundary tolerance | 0.0005 | Stop within this positive distance of the surface in mesh units. Smaller values typically require more steps. |
| Seed | 1 | Use the same nonnegative integer to reproduce a run or change it to sample new paths. |
| Output prefix | `field` | For example, `results/spot` produces `results/spot.bmp` and `results/spot.csv` under the working directory shown at startup. |

If either output exists, press **Enter** to keep it. The next prompt suggests an unused prefix such as `field_1`. Press **Enter** again to accept it, or type a name of your own. To replace existing files, answer **Y** at the overwrite prompt.

After the solve, press **Y** to reuse your choices as the next defaults or **Enter** to finish. Changing meshes resets the slice to the new midpoint.

For unattended runs, the existing command-line options are still available through `PDESolver --help`.

### Read the results

The BMP maps the estimated field to blue, teal and yellow. Each image scales independently. Exterior pixels are black. For numerical comparisons, use the CSV columns `exact`, `estimate` and `error` (estimate minus exact). For WoP, `starts_only` reconstructs the same queries using only the launch sample from each path.

![Exact field on Spot and absolute error from the same paths with and without intermediate exits](docs/spot-comparison.png)

The first-run defaults use 5,928 interior queries, 644 probes and 20,608 paths on the untransformed Spot mesh. At seed 1, reusing 28,147 intermediate exits reduced root mean square error (RMSE) from 0.010438 to 0.005165. The two error panels use the same scale. Reused exits are correlated with the paths that produced them.

These are the mean errors across [16 paired seeds per problem](docs/spot-errors.csv) on Apple Silicon, using the renderer's float vertices and double-precision walks.

| Problem | Starts only | With reuse |
| --- | ---: | ---: |
| Harmonic | 0.00965 | 0.00546 |
| Poisson | 0.01080 | 0.00620 |

Both estimates use WoP. To compare WoP and WoS, match total path count or elapsed time because the walk count has a different meaning for each method.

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
