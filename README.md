# PDE-Solver

`PDESolver` uses Monte Carlo walks to solve steady fields and the time-dependent heat equation on closed 3D triangle meshes. It shares the scene objects, primitives, ray queries and BVH design of [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer). MiniFB displays the estimate, the exact solution and the absolute error.

**Try Gaussian heat.** Press Enter for Spot, choose **7** at the problem prompt, then choose **3** for [space-time Walk on Probes](docs/GaussianHeat.md). Press Enter through the remaining settings. After playback press **Esc**, then **Y** to change the time settings and replay the paths. Choose **1** for the original WoP or **2** for WoS.

**Try [space-time Walk on Probes](#boundary-heating-and-replay).** Choose **2** for the cube, **8** for boundary heating and **3** for ST-WoP. After playback press **Esc**, then **Y** to edit the heater and replay the same paths.

![Walk on Probes heat diffusion on Spot with the estimate, exact solution and absolute error](docs/heat-probes.gif)

## Build and run

### Windows with CMake Tools

1. Open the `PDE-Solver` folder containing `CMakeLists.txt`. With Visual Studio 2026 and CMake 4.2 or newer, select the `vs2026` configure preset and the `vs2026-release` build preset. You can also configure with your installed C++17 toolchain.
2. Build the project and select **PDESolver** as the launch target. Run it in a terminal that accepts keyboard input. Leave the launch arguments empty.
3. Press **Enter** through the prompts to preview the harmonic field on Spot without saving files. To reproduce the animation above, choose **7** at the problem prompt, **1** at the method prompt and accept the remaining defaults.
4. Press **1**, **2** or **3** in MiniFB to view one field, **0** to compare and **Esc** to return to the terminal. Press **Y** to set up another solve or **Enter** to finish.

The program uses [PDEMain.cpp](source/PDEMain.cpp) as its entry point. Run the test suite through CTest.

### macOS and Linux

Use CMake 3.16 or newer, a C++17 compiler and a C compiler for MiniFB. The preview needs a desktop display. On Linux the default MiniFB backend uses X11 and OpenGL development packages. See the [MiniFB platform notes](minifb/README.md).

```sh
git clone git@github.com:MaverickIsKing/PDE-Solver.git
cd PDE-Solver
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
(cd build && ctest --output-on-failure)
```

Run the solver from the repository root.

```sh
./build/PDESolver
```

MiniFB is on by default. To build on a machine without window libraries, disable `BUILD_PDE_PREVIEW`.

```sh
cmake -S . -B build/headless -DBUILD_PDE_PREVIEW=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build/headless --parallel
(cd build/headless && ctest --output-on-failure)
./build/headless/PDESolver
```

## Heat playback

Option **7** starts with a Gaussian hot spot. A walk that runs out of time inside a sphere samples the initial temperature there. A walk that reaches the surface first samples the boundary temperature at the remaining time.

| Method | How heat is sampled |
| --- | --- |
| **1 · [Walk on Probes](docs/heat-probes.gif)** | Nearby points share paths from fixed probe surfaces. Each point samples its own travel time to a shared exit. The terminal reports probe counts, reused exits and RMSE with and without reuse. |
| **2 · [Walk on Spheres](docs/heat-playback.gif)** | Each point launches its own paths. This is the first-run default for heat. |
| **3 · [Space-time Walk on Probes](docs/GaussianHeat.md)** | ST-WoP weights the paths that leave a probe and samples the heat that stays inside it. It stores the spheres along shared paths so you can change diffusivity, end time and frame count without tracing the mesh again. |

The initial hot spot is a Gaussian centered at the slice sample farthest from the mesh boundary. Walks explore all three dimensions. The solver reuses each path across display times, so the same seed gives the same final field at any frame count. MiniFB compares every frame with the [analytic heat solution](docs/Method.md#time-dependent-heat-equation).

| Heat setting | Default | Effect |
| --- | ---: | --- |
| Thermal diffusivity | 0.1 | Larger positive values spread heat faster. Lengths use the longest half-extent of the mesh as one unit. |
| End time | 0.2 | The simulated interval starts at zero and ends at this positive time. |
| Frames | 61 | Choose 2–241 snapshots including both endpoints. More frames smooth playback. |
| Heat image size | 80 | Choose 8–160 pixels per side. Larger images sample more points on the slice. |
| Slice X | Midpoint | Select the section to display and the plane containing the initial hot spot. |
| Walks | 128 | Launches per probe for WoP and ST-WoP or per point for WoS. Try 32 for a quick preview. The ST-WoP cache grows with the number of launches. |
| Boundary tolerance | 0.0005 | Project to the nearest triangle when this close in mesh units. Smaller values usually require more sphere jumps. |
| Seed | 1 | Repeat a run or change the seed to sample different paths. |

For roughly the animation error of 128 WoS walks per point, try **60 ST-WoP walks per probe on Spot** or **23 on the cube** with the other defaults. In a [six-seed check](docs/GaussianHeat.md#whole-walk-counts-for-the-cli), the three methods came within 1.6% of the WoS error on both meshes. The [case 7 comparison](docs/GaussianHeat.md#matched-accuracy) includes the full animation, the final frame and a snapshot-only run, counts table setup and tracing, and reports replay time separately.

MiniFB plays the computed frames and holds the final one. The window title shows the simulation time and current RMSE. The terminal reports **Animation RMSE** over all points and positive times, followed by the final frame's error. The temperature and error scales stay fixed throughout playback.

| Key | Action |
| --- | --- |
| **Space** | Pause or resume. At the end, start again. |
| **Left / Right** | Pause and step one frame backward or forward. |
| **R** | Replay from time zero. |
| **1 / 2 / 3** | Show only the estimate, exact solution or absolute error. |
| **0** | Return to the comparison. |
| **Esc** | Close the window and return to the terminal. |

Interactive saving defaults to **No**. Choose **Y** to save the **final** heat frame as a BMP and a CSV with a `time` column. Both probe methods also save `starts_only`, the estimate before using other probes' exits. At the ST-WoP replay prompt, **Y** reopens the clock and save settings. Mesh, slice, tolerance, walk count and seed stay fixed.

For an unattended run, use `--method stwop`, `wop` or `wos`. All three accept `--walks`, `--epsilon`, `--seed`, `--threads`, `--diffusivity`, `--duration`, `--frames`, `--size` and `--slice`.

```sh
./build/PDESolver --mesh spot --case heat --method stwop --walks 60 --out results/gaussian
```

## Boundary heating and replay

Problem **8** starts the object at zero temperature. Heat enters through the surface, then the interior cools when the surface heater switches off. **3 · Space-time Walk on Probes (ST-WoP)** integrates the time to leave a probe and stores the remaining delay and boundary point. It is the default for this problem. Choose **1** for sampled WoP or **2** for WoS to compare the same heating schedule.

| Prompt | Default | How to choose |
| --- | --- | --- |
| Surface profile | 1 · Uniform | Set the entire surface to 1, or choose **2** for a ramp that heats the positive Z side more strongly. |
| Heating starts | 0 | Use zero to start immediately or a positive time for a delayed pulse. |
| Heating stops | 0.1 | Enter a time after the start, or **0** to leave the heater on. Use an end time beyond shutoff to see cooling. |
| Edit and replay | No | After ST-WoP playback, press **Y** to change diffusivity, end time, frames, profile or switching times. Geometry, tolerance, launch count and seed stay fixed. |

For a warm-up and cooldown, try the ramp on the cube. For a sustained step, try Spot.

```sh
./build/PDESolver --mesh cube --case pulse --method stwop --profile ramp --on 0.02 --off 0.14 --duration 0.4 --diffusivity 0.5 --out results/pulse
./build/PDESolver --mesh spot --case pulse --off 0 --save no
```

The bundled cube has an analytic reference for both profiles. On Spot and other meshes, the preview shows the estimate alone and the CSV omits the exact and error columns. Saved ST-WoP CSVs include `starts_only`, `du_dt` (temperature change per unit time) and `du_dkappa` (change per unit of normalized diffusivity). The [method and benchmark guide](docs/SpaceTimeHeat.md) includes the C++ replay API, assumptions, variance calculation and [five-seed results](docs/space-time-heat.csv).

## Solve a field interactively

Start `PDESolver` with no arguments. Each prompt explains the choice and shows the current default in brackets. **Enter** accepts that value, **Q** quits, and invalid entries get another try. The steady, Gaussian heat and boundary heating menus remember their method and sampling settings separately.

| Problem | Equation or behavior | Extra setting |
| --- | --- | --- |
| 1 · Harmonic | Laplace equation with prescribed boundary values. | None |
| 2 · Poisson | Uniform source of 3. | None |
| 3 · Constant | Check that the harmonic solution stays at 1. | None |
| 4 · Screened Poisson | Absorption pulls the field toward 0.2 away from the boundary. | Positive absorption strength, default **4**. Larger values shorten the reach of boundary data. |
| 5 · Advection–diffusion | Steady transport along Z with diffusion in all directions. | Signed Péclet number, default **2**. Try **−2** to reverse the flow. Strong drift can increase noise. |
| 6 · Anisotropic diffusion | Diffusivity along Y differs from X and Z. | Positive Y/X ratio, default **4**. Use **1** for equal diffusivity. |
| 7 · Heat | Time-dependent diffusion in a 3D volume. | See [heat playback](#heat-playback). |
| 8 · Boundary heating | Surface step or pulse with uniform initial temperature. | See [boundary heating and replay](#boundary-heating-and-replay). |

Examples 1–7 supply boundary values from a known solution so you can measure the numerical error. Changing a coefficient also changes the example's boundary data. Examples 4–8 use the longest half-extent of the mesh to define normalized coordinates. See the [equations and reference functions](docs/Method.md#additional-equations).

| Prompt | First run | How to choose |
| --- | --- | --- |
| Mesh | 1 · Spot | Choose `1` for [Spot](scenes/mesh/spot_smooth.obj), `2` for the cube or paste a closed OBJ file path. Paths may contain spaces. |
| Problem | 1 · Harmonic | Choose a number above. Problems 4–6 ask for an extra coefficient. Heat has its own settings. |
| Method | 1 · WoP for steady, 2 · WoS for heat, 3 · ST-WoP for boundary heating | `1` shares paths across points. `2` starts independent walks at each point. `3` also shares paths across edits. |
| Image size, steady cases | 128 | Width and height in pixels, from 2 to 2048. Larger images take longer. |
| Slice X | Mesh midpoint | Choose an X coordinate inside the displayed bounds or type `M` for the midpoint. The image is a YZ slice. Walks move in 3D. |
| Walks | 32 steady, 128 heat | Paths per probe for either WoP method or per interior point for WoS. Increasing this usually reduces noise. |
| Boundary tolerance | 0.0005 | Stop within this positive distance of the surface in mesh units. Smaller values typically require more steps. |
| Seed | 1 | Use the same nonnegative integer to reproduce a run or change it to sample new paths. |
| CPU threads | All available | Choose a count in the displayed range. Use `1` to run on one thread. The setting applies to steady and heat solves. |
| Save BMP and CSV | No | **Enter** skips all file output. **Y** asks for an output prefix. This choice resets to No for each solve. |
| Output prefix, if saving | `field` | For example, `results/spot` produces `results/spot.bmp` and `results/spot.csv` under the working directory shown at startup. |

If either output exists, press **Enter** to keep it. The next prompt suggests an unused prefix such as `field_1`. Press **Enter** again to accept it, or type a name of your own. To replace existing files, answer **Y** at the overwrite prompt.

After closing the preview, press **Y** to reuse your numerical settings or **Enter** to finish. Changing meshes resets the slice to the new midpoint.

Command-line runs skip the window and save by default. Use `--save no` for statistics only. The additional steady case names are `screened`, `advection` and `anisotropic`, with options `--absorption`, `--drift` and `--diffusion` respectively. See `PDESolver --help` for all options. Redirecting input into the guided setup also skips the window and keeps the interactive save prompt.

### CPU threads

All three methods use the renderer’s [worker loop](source/PDEThreads.h). Each CPU thread claims the next query or path from a shared counter. Press **Enter** at the CPU threads prompt to accept the displayed count. For scripts, `--threads 1` runs serially and omitting the flag uses all available hardware threads.

With the same build, inputs and seed, changing the thread count gives the same field. Steady walks now assign a random stream to each query or probe launch, so their samples differ from earlier versions. [How the workers share paths](docs/Method.md#cpu-threads)

### Read the results

![Screened Poisson in the MiniFB comparison window](docs/solver-preview.png)

When a reference is available, MiniFB shows the **estimate**, **exact solution** and **absolute error** from left to right. The first two share a blue–teal–yellow scale. The error scale runs from dark blue at zero through red to gold at the largest absolute error in the comparison. Black marks points outside the mesh. Press **1**, **2** or **3** for one field and **0** for all three.

The title shows the method and **root mean square error (RMSE)**. The terminal also reports the final mean and maximum absolute errors. Only interior samples count toward these statistics. WoP displays the estimate with reused exits.

The optional color BMP uses the estimate range for steady cases and the playback range for heat. The CSV columns `exact`, `estimate` and `error` give the reference, final value and signed difference at each point. For WoP, `starts_only` uses only the launch sample from each path.

### Effect of reusing exits

![Exact field on Spot and absolute error from the same paths with and without intermediate exits](docs/spot-comparison.png)

This figure shows the **exact field**, **absolute error from launches alone** and **absolute error with reuse**. The two error images share a scale from 0 to 0.03453.

The default harmonic solve on Spot uses 5,928 queries, 644 probes and 20,608 paths. At seed 1, reusing 27,497 intermediate exits reduced RMSE from 0.011537 to 0.005204. Reused exits are correlated with the paths that produced them.

These are the mean errors across [16 paired seeds per problem](docs/spot-errors.csv) on Apple Silicon, using float mesh vertices and double-precision walks.

| Problem | Starts only | With reuse |
| --- | ---: | ---: |
| Harmonic | 0.01015 | 0.00558 |
| Poisson | 0.01125 | 0.00647 |

Both estimates use WoP. To compare WoP and WoS, match total path count or elapsed time because the walk count has a different meaning for each method.

## One geometry framework for rays and PDEs

Link the `Walks` CMake target to use both the solver and the original `Geometry` library. A `Scene` owns each transformed `SceneObject`, and the object owns its primitives. Ray queries support triangles, spheres and disks. PDEs use a closed triangle mesh. The [scene test](tests/TestScene.cpp) compares direct, octree and BVH ray hits with a surface projection, then solves both steady and time-dependent problems on those same triangles.

```cpp
#include "Scene.h"
#include "PDESolver.h"

int main()
{
    Scene scene;
    auto* cube = scene.CreateSceneObject(Vector3f(0), Vector3f(0), 1.0f);
    cube->CreatePrimitivesFromMesh("scenes/mesh/cube.obj", true);
    scene.BuildBVH();
    Intersection hit{};
    scene.Intersect({Vector3f(0), Vector3f(1, 0, 0)}, hit);

    const PDESolver solver(*cube);
    PDESolver::Problem linear{[](const Vector3d& p) { return p.z; }};
    const auto field = solver.Solve(linear, {{0, 0, 0}}, {});

    // Prescribe temperature 1 initially and 0 on the mesh boundary.
    PDESolver::HeatProblem heat{
        [](const Vector3d&) { return 1.0; },
        [](const Vector3d&, double) { return 0.0; }
    };
    PDESolver::HeatOptions options;
    options.sampling.method = PDESolver::WALK_ON_PROBES;
    options.sampling.walks = 128;
    const auto slice = solver.MakeSlice(80, 0.0);
    const auto sequence = solver.SolveHeat(heat, slice.points, options);
    std::cout << field.values.front() << " " << sequence.frames.size() << '\n';
}
```

Keep the scene alive while the solver uses its triangles. Pass `true` when loading a PDE mesh to check that two faces share each edge. The loader does not detect self-intersections.

`SolveHeat` accepts a slice or arbitrary interior points. In the C++ API `HeatOptions::diffusivity` is in world length squared per time unit. Set the walk count, seed and tolerance through `HeatOptions::sampling`. Both C++ entry points default to one worker. For thread-safe boundary and initial functions, use `solver.Solve(problem, points, options, workers)` for steady problems or set `HeatOptions::workers` for heat.

Set `options.sampling.method = PDESolver::SPACE_TIME_WALK_ON_PROBES` for a single solve with nonuniform initial data. To reuse the cache, see the [field replay API](docs/GaussianHeat.md#replaying-an-initial-field) or the [compact pulse API](docs/SpaceTimeHeat.md#problem-and-api).

`PDESolver::Problem` accepts a positive diagonal `diffusion` vector, nonnegative `absorption`, a `drift` vector and a scalar `source` in world coordinates. These coefficients are constant. Nonzero drift requires a zero source. All cases use Dirichlet boundary values.

## Where the extension lives

| Source | Role |
| --- | --- |
| [SceneObject.cpp](source/SceneObject.cpp), [Triangle.cpp](source/Triangle.cpp) | Load and transform triangles, check boundary faces, project points and count crossings. |
| [BVH.cpp](source/BVH.cpp) | Use one hierarchy for `RayIntersect`, `Contains` and `ClosestPoint`. |
| [PDEProbes.h](source/PDEProbes.h) | Place probes and find nearby probes for both steady and heat walks. |
| [PDESolver.cpp](source/PDESolver.cpp) | Classify queries, trace steady walks, accumulate moments and reconstruct the field. |
| [PDEThreads.h](source/PDEThreads.h) | Distribute queries or paths across CPU threads with one atomic counter and join the workers. |
| [PDEConsole.h](source/PDEConsole.h), [PDEOptions.cpp](source/PDEOptions.cpp), [PDEPrompts.cpp](source/PDEPrompts.cpp) | Share settings and input validation between command-line flags and the guided menu. |
| [HeatSolver.cpp](source/HeatSolver.cpp), [HeatWalk.h](source/HeatWalk.h) | Sample exit times and initial positions and trace WoS paths across frames. |
| [HeatProbes.cpp](source/HeatProbes.cpp) | Connect points to shared exits, track travel times and reuse the remaining paths. |
| [HeatBall.cpp](source/HeatBall.cpp) | Build and verify the conditional exit-time distribution in the unit ball. |
| [HeatPaths.cpp](source/HeatPaths.cpp), [SpaceTimeHeat.h](source/SpaceTimeHeat.h), [SpaceTimeHeat.cpp](source/SpaceTimeHeat.cpp) | Trace either cache and evaluate pulse schedules, times and sensitivities. |
| [HeatField.cpp](source/HeatField.cpp), [HeatRadius.cpp](source/HeatRadius.cpp) | Replay arbitrary initial and boundary temperatures and sample conditional interior radii. |
| [HeatDemo.cpp](source/HeatDemo.cpp), [HeatGaussian.cpp](source/HeatGaussian.cpp), [HeatPulse.cpp](source/HeatPulse.cpp) | Run the heat examples and compute the Gaussian and cube references. |
| [TestHeatField.cpp](tests/TestHeatField.cpp), [GaussianBenchmark.cpp](benchmarks/GaussianBenchmark.cpp) | Check nonuniform replay and measure case 7 error and solve time. |
| [TestHeatBall.cpp](tests/TestHeatBall.cpp), [TestSpaceTimeHeat.cpp](tests/TestSpaceTimeHeat.cpp), [HeatBenchmark.cpp](benchmarks/HeatBenchmark.cpp) | Validate the kernel and replay, then compare methods across seeds. |
| [PDESampler.h](source/PDESampler.h) | Sample centered and off-center sphere exits reproducibly. |
| [PDEKernel.h](source/PDEKernel.h) | Compute screened exit weights and the radial factors for probe reconstruction. |
| [PDEImage.cpp](source/PDEImage.cpp), [PDEPreview.cpp](source/PDEPreview.cpp) | Measure error, write optional exports and draw the comparison in MiniFB. |
| [TestSolver.cpp](tests/TestSolver.cpp), [TestHeat.cpp](tests/TestHeat.cpp), [TestScene.cpp](tests/TestScene.cpp) | Check geometry, analytic solutions, random sampling and reuse of a transformed scene object. |

The [method guide](docs/Method.md) gives the equations, estimators and sources of bias. The steady WoP solver uses a degree-two expansion inspired by [Huang, Zhu, Fang and Liu](https://t7imal.github.io/projects/2026wop/). The [heat extension](docs/Method.md#walk-on-probes-for-heat) keeps individual time-stamped jumps.

The original renderer credits the [FortuneRenderer course implementation](https://github.com/woyaofacai/FortuneRenderer). Bundled dependencies include [GLM](glm/copying.txt), [MiniFB](minifb/LICENSE), and [tinyobjloader](source/tiny_obj_loader.h).
