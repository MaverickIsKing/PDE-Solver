# PDE-Solver

`PDESolver` runs multithreaded Monte Carlo walks on triangle meshes and 3D Gaussian splats. It shares geometry, ray queries, the BVH, camera conventions and CPU work distribution with [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer). One MiniFB window compares fields, plays heat over time and lets you orbit rendered models. All computation runs on the CPU.

**Compare splats with real photos.** Run `PDESolver` without arguments. Choose mesh **4** for a studio socket block or **5** for an original propeller plane. Press **Enter** to accept case **11** and the remaining defaults. Both examples run offline on the CPU with zero injected noise. Saving is optional.

![Original Gaussian rendering, Walk on Probes and a real held-out studio photograph](docs/studio-comparison.png)

The default loads the fitted Gaussians directly, with **no triangle mesh at runtime**. Leave new surface samples at **0** for this workflow. The model was prepared using 17 studio photographs. On **six separate photos**, one Walk on Probes (WoP) path per splat and eight refinement sweeps raised pooled foreground PSNR from **21.786 to 21.824 dB** and SSIM from **0.65479 to 0.65959**. Five views improved. The [comparison report](docs/Comparison.md) includes the regression and the plane measurements.

**Where is WoP faster?** With the graph ready, pure WoP at 128 scattered points beat full-graph preconditioned conjugate gradient (PCG) by **6.4×** on the studio part and **14.1×** on the plane. At 4,096 points PCG won on both. For a full solve, the default hybrid runs close to PCG and pure WoP costs more. See the [matched-error CPU benchmark](docs/WalkOnProbes.md) for budgets, timing scope, controls and papers. Run the **compare_solvers** target in CMake Tools to repeat it.

![Original plane, graph WoP and an independently ray-traced reference](docs/plane-comparison.png)

The plane is a controlled synthetic example. Its references come from tracing the [original triangles](scenes/mesh/plane.obj) through the BVH. In both comparisons, use **Left/Right** to change camera, **4** for PCG and **0** to restore the three panels.

**Try the clownfish.** Run `PDESolver` without arguments, choose **3** for Blub and **10** for color restoration. Press **Enter** through the other prompts. The program samples 32,768 splats, adds controlled noise and uses Walk on Probes (WoP) to restore the color. Drag to rotate the three views together. Press **3** for the clean fish, **4** for the error and **0** to compare. For the blue fish, enter `original` at the texture prompt.

![Blub with clownfish markings in the noisy, restored and clean views](docs/restoration-blub.png)

In a three-view test with synthetic noise, foreground PSNR improved from **23.91 to 27.35 dB** on Blub and **23.32 to 29.24 dB** on Spot. The window reports the current view. The [Gaussian guide](docs/Gaussian.md#measurements) gives the settings and [30 validation runs](docs/Gaussian.md#results-across-noise-levels) on these two meshes.

**Try graph heat.** Choose **1** for Spot and **8** for diffusion on the splats. Use **Space** to pause and drag the timeline to inspect the WoP estimate, implicit Euler solution and their difference. Press **4** to see the original colors.

![Graph heat, implicit reference and absolute difference on Spot](docs/graph-heat.gif)

**Try heat inside a mesh.** Press Enter for Spot, choose **7** at the problem prompt, then **1** for WoP or **2** for Walk on Spheres (WoS). The comparison uses a known analytic solution.

![Walk on Probes heat diffusion on Spot with the estimate, exact solution and absolute error](docs/heat-probes.gif)

## Build and run

### Windows with CMake Tools

1. Open the `PDE-Solver` folder containing `CMakeLists.txt`. Select the `vs2022` or `vs2026` configure preset for your installation, then the corresponding `-release` build preset. The presets need CMake 3.21+ for [Visual Studio 2022](https://cmake.org/cmake/help/latest/generator/Visual%20Studio%2017%202022.html) or 4.2+ for [Visual Studio 2026](https://cmake.org/cmake/help/latest/generator/Visual%20Studio%2018%202026.html). A manual C++17 configuration also works.
2. Build the project and select **PDESolver** as the launch target. Run it in a terminal that accepts keyboard input. Leave the launch arguments empty.
3. Press **Enter** through the prompts to preview the harmonic field on Spot without saving files. CMake unpacks the fitted PLYs and copies the meshes, textures, photographs and calibration files beside the executable. Keep its `scenes` folder with it if you move it.
4. Press **1**, **2** or **3** in MiniFB to view one field, **0** to compare and **Esc** to return to the terminal. Press **Y** to set up another solve or **Enter** to finish.

Use the matching CTest preset to run the geometry, solver, splatting, display and interactive setup tests. The build uses vendored libraries. To collect the executable, sample assets and dependency notices in a separate folder, run `cmake --install build/vs2022 --config Release --prefix build/package` from the project root. Substitute `vs2026` if you chose that preset.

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

## Gaussian splatting

Choose a sample mesh or paste the path to a trained 3DGS PLY. For a surface mesh, the program generates oriented splats from the triangles and lights them with BVH shadow rays. Spot uses its original UV markings. Blub uses a procedural clownfish pattern by default. For a trained scene, the renderer retains the model's anisotropic scales, rotations, opacity and directional color coefficients.

| Problem | Model | Reference |
| --- | --- | --- |
| **8 · Graph heat** | Diffusion on a sparse graph of nearby splats, using a WoP estimator with shared exits. | Independent implicit Euler solve on the same graph. |
| **9 · Gaussian volume** | WoP or WoS for spatially varying diffusion and absorption. Samples are taken at the splat centers inside a padded box. | Analytic field evaluated at each center. |
| **10 · Color restoration** | Edge-aware screened diffusion on the splat graph, applied to each RGB channel. | Held-out clean render when adding synthetic noise. Otherwise the third panel measures change. |
| **11 · View comparison** | Load fitted splats or refit on the OBJ, then solve a visibility-weighted graph PDE with WoP and PCG. | Separate studio photos or ray-traced views. Fixed cameras, no injected noise. |

The [Gaussian guide](docs/Gaussian.md) describes the graph operator, probe estimator, volume solver, supported PLY properties, controls, measurements and paper references. Cases 8–10 can use an existing PLY. Case 11 reads the bundled PLYs directly. The **prepare_models** target recreates them offline from the original geometry and training data.

The interactive setup defaults to **no files**. Saving a Gaussian result writes a final BMP, a CSV of active samples and a recolored 3DGS PLY. Use a fresh output prefix. In case 11 the BMP is a contact sheet of all six views and the CSV contains per-view and pooled scores. Scripted runs skip MiniFB and save by default.

```sh
./build/PDESolver --case compare --mesh studio --save no
./build/PDESolver --case compare --mesh plane --save no
./build/PDESolver --case gaussian --mesh spot --out results/graph
./build/PDESolver --case gaussian-volume --mesh blub --method wop --save no
./build/PDESolver --case restore --mesh blub --out results/clownfish
```

## Heat playback

Option **7** uses the same method menu as the six steady problems. The walk samples the initial temperature if it runs out of time inside a sphere, or the boundary temperature if it reaches the surface first.

| Method | How heat is sampled |
| --- | --- |
| **1 · [Walk on Probes](docs/heat-probes.gif)** | Nearby points share paths from fixed probe surfaces. Each point samples its own travel time to a shared exit. The terminal reports probe counts, reused exits and RMSE with and without reuse. |
| **2 · [Walk on Spheres](docs/heat-playback.gif)** | Each point launches its own paths. This is the first-run default for heat. |

The initial hot spot is a Gaussian centered at the slice sample farthest from the mesh boundary. Walks explore all three dimensions. The solver reuses each path across display times, so the same seed gives the same final field at any frame count. MiniFB compares every frame with the [analytic heat solution](docs/Method.md#time-dependent-heat-equation).

| Heat setting | Default | Effect |
| --- | ---: | --- |
| Thermal diffusivity | 0.1 | Larger positive values spread heat faster. Lengths use the longest half-extent of the mesh as one unit. |
| End time | 0.2 | The simulated interval starts at zero and ends at this positive time. |
| Frames | 61 | Choose 2–241 snapshots including both endpoints. More frames smooth playback. |
| Heat image size | 80 | Choose 8–160 pixels per side. Larger images sample more points on the slice. |
| Slice X | Midpoint | Select the section to display and the plane containing the initial hot spot. |
| Walks | 128 | Launches per probe for WoP or per point for WoS. Try 32 for a quick preview or 512 to reduce sampling noise. |
| Boundary tolerance | 0.0005 | Project to the nearest triangle when this close in mesh units. Smaller values usually require more sphere jumps. |
| Seed | 1 | Repeat a run or change the seed to sample different paths. |

On Spot at 80 × 80 with 61 frames and seed 1, WoP used 393 probes for 2,314 points. Reusing 26,008 intermediate exits reduced final RMSE from 0.01031 to 0.00773. WoS reached 0.00779. Both used the default walk count. In this run on Apple Silicon, WoP took about 1.9 seconds and WoS took 0.9 seconds. WoP launched fewer paths, but sampling the travel time to each shared exit added work. Results depend on the mesh, settings and seed.

MiniFB plays the computed frames and holds the final one. The window title shows the simulation time and current RMSE. The temperature and error scales stay fixed throughout playback.

| Key | Action |
| --- | --- |
| **Space** | Pause or resume. At the end, start again. |
| **Left / Right** | Pause and step one frame backward or forward. |
| **R** | Replay from time zero. |
| **1 / 2 / 3** | Show only the estimate, exact solution or absolute error. |
| **0** | Return to the comparison. |
| **Esc** | Close the window and return to the terminal. |

Interactive saving defaults to **No**. Choose **Y** to save the **final** heat frame as a BMP and a CSV with a `time` column. WoP also saves `starts_only`. For unattended runs, use `--case heat --method wop` or `--case heat --method wos`. Both accept `--walks`, `--epsilon`, `--seed`, `--threads`, `--diffusivity`, `--duration`, `--frames`, `--size` and `--slice`.

## Solve a field interactively

Start `PDESolver` with no arguments. Each prompt explains the choice and shows the current default in brackets. **Enter** accepts that value, **Q** quits, and invalid entries get another try. Heat and steady problems remember their method and sampling settings separately.

| Problem | Equation or behavior | Extra setting |
| --- | --- | --- |
| 1 · Harmonic | Laplace equation with prescribed boundary values. | None |
| 2 · Poisson | Uniform source of 3. | None |
| 3 · Constant | Check that the harmonic solution stays at 1. | None |
| 4 · Screened Poisson | Absorption pulls the field toward 0.2 away from the boundary. | Positive absorption strength, default **4**. Larger values shorten the reach of boundary data. |
| 5 · Advection–diffusion | Steady transport along Z with diffusion in all directions. | Signed Péclet number, default **2**. Try **−2** to reverse the flow. Strong drift can increase noise. |
| 6 · Anisotropic diffusion | Diffusivity along Y differs from X and Z. | Positive Y/X ratio, default **4**. Use **1** for equal diffusivity. |
| 7 · Heat | Time-dependent diffusion in a 3D volume. | See [heat playback](#heat-playback). |
| 8 · Gaussian graph heat | Heat on the splat graph. | Source, width, diffusivity, end time and frames. |
| 9 · Gaussian volume | Variable-coefficient PDE at the splats. | Diffusivity variation, default **0.5**. |
| 10 · Gaussian color restoration | Filter observed RGB with WoP. | Noise and smoothing strength. Choose **0** noise to filter without adding noise. |
| 11 · Gaussian view comparison | Compare conventional rendering, PCG and WoP on known cameras. | 4 or 5, fitted PLY, smoothing 0.35, one walk, eight refinement sweeps, 380 × 380. Set sweeps to zero for pure walks. |

Cases 1–7 supply boundary values from a known solution so you can measure the numerical error. Changing a coefficient also changes the example's boundary data. Examples 4–7 use the longest half-extent of the mesh to define normalized coordinates. See the [equations and reference functions](docs/Method.md#additional-equations).

| Prompt | First run | How to choose |
| --- | --- | --- |
| Mesh | 1 · Spot | Choose `1` for [Spot](scenes/mesh/spot_smooth.obj), `2` for the cube, `3` for [Blub](scenes/mesh/blub.obj), `4` for the [studio part](scenes/mesh/studio/README.md) or `5` for the [plane](scenes/mesh/plane-README.txt). Paste a closed OBJ path for cases 1–7. Cases 8–10 also accept open OBJ surfaces and trained 3DGS PLY files. |
| Problem | 1 · Harmonic | Choose a number above. Problems 4–6 ask for an extra coefficient. Heat has its own settings. |
| Method | 1 · WoP for steady, 2 · WoS for heat | `1` shares samples across points with Walk on Probes. `2` starts independent walks at each point with Walk on Spheres. |
| Image size, steady cases | 128 | Width and height in pixels, from 2 to 2048. Larger images take longer. |
| Slice X | Mesh midpoint | Choose an X coordinate inside the displayed bounds or type `M` for the midpoint. The image is a YZ slice. Walks move in 3D. |
| Walks | 32 steady, 128 heat | Paths per probe for WoP or per interior point for WoS. Increasing this usually reduces noise. |
| Boundary tolerance | 0.0005 | Stop within this positive distance of the surface in mesh units. Smaller values typically require more steps. |
| Seed | 1 | Use the same nonnegative integer to reproduce a run or change it to sample new paths. |
| CPU threads | All available | Choose a count in the displayed range. Use `1` to run on one thread. The setting applies to all eleven cases. |
| Save results | No | **Enter** skips all file output. **Y** asks for an output prefix. This choice resets to No for each solve. |
| Output prefix, if saving | `field` | For example, `results/spot` produces `results/spot.bmp` and `results/spot.csv` under the working directory shown at startup. |

If any output exists, press **Enter** to keep it. The next prompt suggests an unused prefix such as `field_1`. Press **Enter** again to accept it, or type a name of your own. To replace existing files, answer **Y** at the overwrite prompt.

After closing the preview, press **Y** to reuse your numerical settings or **Enter** to finish. Changing meshes resets the slice to the new midpoint.

Command-line runs skip the window and save by default. Use `--save no` for statistics only. The additional steady case names are `screened`, `advection` and `anisotropic`, with options `--absorption`, `--drift` and `--diffusion` respectively. See `PDESolver --help` for all options. Redirecting input into the guided setup also skips the window and keeps the interactive save prompt.

### CPU threads

All eleven problems use the renderer’s [worker loop](source/PDEThreads.h). Each CPU thread claims the next query or path from a shared counter. Press **Enter** at the CPU threads prompt to accept the displayed count. For scripts, `--threads 1` runs serially and omitting the flag uses all available hardware threads.

With the same build, inputs and seed, changing the thread count gives the same field. Steady walks now assign a random stream to each query or probe launch, so their samples differ from earlier versions. [How the workers share paths](docs/Method.md#cpu-threads)

### Read the mesh slice results

![Screened Poisson in the MiniFB comparison window](docs/solver-preview.png)

From left to right, MiniFB shows the **estimate**, **exact solution** and **absolute error**. The first two share a blue–teal–yellow scale. The error scale runs from dark blue at zero through red to gold at the largest absolute error in the comparison. Black marks points outside the mesh. Press **1**, **2** or **3** for one field and **0** for all three.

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

Link the `Walks` CMake target to use both the solver and the original `Geometry` library. A `Scene` owns each transformed `SceneObject`, and the object owns its primitives. Ray queries support triangles, spheres and disks. The mesh volume problems use a closed triangle mesh. The `Gaussians` target adds surface sampling, 3DGS I/O, graph walks and splat rendering. The `Display` target implements the shared controls and canvas independently of MiniFB. The [scene test](tests/TestScene.cpp) compares direct, octree and BVH ray hits with a surface projection, then solves both steady and time-dependent problems on those same triangles.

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

`PDESolver::Problem` accepts a positive diagonal `diffusion` vector, nonnegative `absorption`, a `drift` vector and a scalar `source` in world coordinates. These coefficients are constant. Nonzero drift requires a zero source. The mesh solvers use Dirichlet boundary values. [`PDESolver::SolveVariable`](source/VariableSolver.cpp) accepts spatial coefficient and source functions.

## Where the extension lives

| Source | Role |
| --- | --- |
| [SceneObject.cpp](source/SceneObject.cpp), [Triangle.cpp](source/Triangle.cpp) | Load and transform triangles, check boundary faces, project points and count crossings. |
| [BVH.cpp](source/BVH.cpp) | Use one hierarchy for `RayIntersect`, `Contains` and `ClosestPoint`. |
| [PDEProbes.h](source/PDEProbes.h) | Place probes and find nearby probes for both steady and heat walks. |
| [PDESolver.cpp](source/PDESolver.cpp) | Classify queries, trace steady walks, accumulate moments and reconstruct the field. |
| [PDEThreads.h](source/PDEThreads.h) | Distribute queries or paths across CPU threads with one atomic counter and join the workers. |
| [HeatSolver.cpp](source/HeatSolver.cpp), [HeatWalk.h](source/HeatWalk.h) | Sample exit times and initial positions and trace WoS paths across frames. |
| [HeatProbes.cpp](source/HeatProbes.cpp) | Connect points to shared exits, track travel times and reuse the remaining paths. |
| [PDESampler.h](source/PDESampler.h) | Sample centered and off-center sphere exits reproducibly. |
| [PDEKernel.h](source/PDEKernel.h) | Compute screened exit weights and the radial factors for probe reconstruction. |
| [PDEMain.cpp](source/PDEMain.cpp), [PDEPrompts.cpp](source/PDEPrompts.cpp), [PDESettings.cpp](source/PDESettings.cpp) | Run the guided setup and validate options shared with scripts. |
| [PDEExamples.cpp](source/PDEExamples.cpp), [GaussianExamples.cpp](source/GaussianExamples.cpp) | Configure the mesh and splat experiments and report measurements. |
| [GaussianScene.cpp](source/GaussianScene.cpp), [GaussianPLY.cpp](source/GaussianPLY.cpp) | Sample and light a textured OBJ or read and write a 3DGS model. |
| [Camera.cpp](source/Camera.cpp), [GaussianRenderer.cpp](source/GaussianRenderer.cpp) | Project 3D covariances and composite depth-ordered splats on CPU tiles. |
| [GaussianGraph.cpp](source/GaussianGraph.cpp), [GaussianProbes.cpp](source/GaussianProbes.cpp) | Build the weighted graph, solve the implicit system and sample shared graph exits. |
| [GaussianRGB.cpp](source/GaussianRGB.cpp) | Evaluate selected graph rows, reuse two-node probe estimates, refine RGB and run multithreaded PCG. |
| [BenchmarkSolvers.cpp](tests/BenchmarkSolvers.cpp), [TestRGB.cpp](tests/TestRGB.cpp) | Measure matched solver accuracy and verify seeded estimates, constant channels and exact pairs. |
| [GaussianSolver.cpp](source/GaussianSolver.cpp), [GaussianDenoise.cpp](source/GaussianDenoise.cpp) | Run graph heat, the [variable-coefficient volume solver](source/VariableSolver.cpp) and RGB restoration. |
| [GaussianCapture.cpp](source/GaussianCapture.cpp), [PlaneViews.cpp](source/PlaneViews.cpp) | Read calibrated photos, generate synthetic views and fit fixed-geometry splat colors. |
| [ComparisonImage.cpp](source/ComparisonImage.cpp), [ImageScore.cpp](source/ImageScore.cpp) | Score the three methods against unseen cameras and display or save aligned comparisons. |
| [PDEImage.cpp](source/PDEImage.cpp), [GaussianImage.cpp](source/GaussianImage.cpp), [ColorImage.cpp](source/ColorImage.cpp) | Prepare field comparisons, score results and write optional exports. |
| [Display](source/display), [PDEPreview.cpp](source/PDEPreview.cpp) | Lay out the shared comparison, handle playback and camera controls, and connect to MiniFB. |
| [TestSolver.cpp](tests/TestSolver.cpp), [TestHeat.cpp](tests/TestHeat.cpp), [TestScene.cpp](tests/TestScene.cpp) | Check geometry, analytic solutions, random sampling and reuse of a transformed scene object. |

The [method guide](docs/Method.md) gives the equations, estimators and sources of bias. The steady WoP solver uses a degree-two expansion inspired by [Huang, Zhu, Fang and Liu](https://t7imal.github.io/projects/2026wop/). The [heat extension](docs/Method.md#walk-on-probes-for-heat) keeps individual time-stamped jumps.

The original renderer credits the [FortuneRenderer course implementation](https://github.com/woyaofacai/FortuneRenderer). Bundled dependencies include [GLM](glm/copying.txt), [MiniFB](minifb/LICENSE), [tinyobjloader](source/tiny_obj_loader.h), [stb_image](source/stb_image.h) and a rasterized subset of [IBM Plex](source/display/OFL.txt). The studio example uses [T-LESS under CC BY 4.0](scenes/mesh/studio/README.md). See the [mesh and display credits](docs/Gaussian.md#model-and-display-credits).
