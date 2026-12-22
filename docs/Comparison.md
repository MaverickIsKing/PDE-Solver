# Do the rendered views improve?

**Slightly, on both examples.** The default WoP solve with eight refinement sweeps reduced foreground RGB mean squared error by **0.85%** on six photos of the socket block and **0.34%** on six ray-traced views of the plane. The graph regularization accounts for the change. Converged PCG gives nearly the same image. For solve times at matched numerical accuracy, including pure WoP and individual queries, see [When does Walk on Probes pay off?](WalkOnProbes.md)

## Run the comparison

Launch **PDESolver** from CMake Tools. Choose **4** for the real object or **5** for the plane. Press **Enter** to accept case **11** and the defaults. The application reads the fitted PLY, solves the PDE twice and opens MiniFB on the first camera. Leave **New surface samples** at **0** for mesh-free input. The default is **one walk per launch probe** followed by **eight deterministic sweeps**. Use zero sweeps for pure WoP. Increase walks to 40 for the socket block or 48 for the plane as a starting point when running without refinement. No scene download, CUDA, training framework or external image processor is needed.

- **Left / Right** steps through the six cameras. Space and the slider use the same controls as heat playback. Each camera stays aligned with its reference.
- **1**, **2** and **3** focus the original render, WoP and reference. **4** shows PCG. **0** restores the comparison. **Esc** closes it.
- **Enter** at the save prompt leaves the disk untouched. **Y** saves a contact sheet in the order original, PCG, WoP, reference, a CSV of scores and the WoP result as a 3DGS PLY.

For scripted runs, use the executable from your build directory. Add `.exe` on Windows.

```sh
./build/PDESolver --case compare --mesh studio --save no
./build/PDESolver --case compare --mesh plane --out results/plane
```

To repeat the [36 measurements](comparison.csv), select the **compare_views** CMake target in a Release build. The target writes `comparison.csv` in the build directory. With a multi-configuration generator, replace `build` with the configured build path, for example `build/vs2022`.

```sh
cmake --build build --config Release --target compare_views
```

### Rebuild the models offline

CMake unpacks [models.zip](../scenes/models.zip) beside the executable. It contains `studio.ply`, `plane.ply` and six 8-bit plane reference BMPs. Each PLY carries the original fitted color and `pde_confidence` per splat. The real reference photographs and poses are in [the studio folder](../scenes/mesh/studio/README.md).

Enter **90000** at the surface-sample prompt to repeat the original fit on the OBJ, or choose any count from 1,024 to 100,000 for a different density. To regenerate both models and the six reference images, build **prepare_models**. It writes `prepared/` and `models.zip` under the build directory and verifies that the saved plane references reproduce the CPU tracer's displayed pixels. The original inputs remain untouched. The PLY stores single-precision log scales and confidence, so a fresh in-memory fit can differ slightly from the saved model.

```sh
cmake --build build --config Release --target prepare_models
```

## What the two examples measure

![Original fitted Gaussians and WoP compared with a separate Canon photograph](studio-comparison.png)

**Studio socket block.** The [T-LESS subset](../scenes/mesh/studio/README.md) contains an industrial part, its CAD mesh, registered Canon photos and camera poses. The fit uses 17 views. Three separate development views informed the sampling density and color weighting. Six further views are reserved for measurement. All 26 photos, including the development set, are versioned. The labels below are original camera IDs. The split belongs to this experiment.

![The original propeller plane and a ray-traced reference](plane-comparison.png)

**Propeller plane.** The [original aircraft](../scenes/mesh/plane-README.txt) uses 18 generated training views. A [CPU ray query through the triangle BVH](../source/PlaneViews.cpp) computes colors at each intersection with a fixed key light, shadows and reflections. Six different angles have 2 × 2 supersampled references. The thin propeller, stripes and moving canopy highlight test details that a fixed, view-independent color per splat cannot always reproduce.

Both runs use **known geometry**. The model starts with 90,000 oriented ellipses sampled on the mesh. After dropping splats with zero training visibility, the socket block has 89,729 splats and the plane has 89,913 in this build. The CPU fits RGB only. Positions, scales, rotations and opacity stay fixed. This measures color regularization for a compact reconstruction. It does not establish a gain for fully optimized, view-dependent 3DGS scenes. No synthetic noise is injected in either comparison.

## Scores with the default settings

The tables use seed 1, one walk per launch probe, eight refinement sweeps, smoothing strength 0.35, and 380 × 380 images. Higher PSNR and SSIM are better. Each method uses identical geometry, visibility, camera poses and references.

| Scene | Method | Foreground PSNR | Foreground SSIM | Full-frame PSNR |
| --- | --- | ---: | ---: | ---: |
| Real | Original 3DGS | 21.7864 dB | 0.65479 | 27.2789 dB |
| Real | PCG | 21.8237 dB | 0.65968 | 27.3157 dB |
| Real | WoP + refinement | 21.8236 dB | 0.65959 | 27.3155 dB |
| Plane | Original 3DGS | 16.8158 dB | 0.72076 | 24.7352 dB |
| Plane | PCG | 16.8306 dB | 0.72637 | 24.7500 dB |
| Plane | WoP + refinement | 16.8306 dB | 0.72638 | 24.7500 dB |

| Studio camera | Original PSNR | PCG PSNR | WoP PSNR | WoP gain over original |
| --- | ---: | ---: | ---: | ---: |
| 0353 | 22.329 | 22.367 | 22.366 | +0.037 dB |
| 0153 | 20.512 | 20.545 | 20.546 | +0.034 dB |
| 0246 | 21.033 | 21.105 | 21.104 | +0.072 dB |
| 0317 | 22.220 | 22.274 | 22.274 | +0.054 dB |
| 0412 | 22.271 | 22.254 | 22.254 | −0.017 dB |
| 0443 | 23.283 | 23.302 | 23.302 | +0.018 dB |

The full [studio scores](studio-views.csv) and [plane scores](plane-views.csv) include each view's foreground count and full-frame result. The default improved five of six studio views and all six plane views. Differences above use unrounded scores. The CSV label `WoP` includes the selected refinement sweeps.

## Accuracy and computation time

Apple M1, Apple Clang 21, Release, six CPU workers. The table gives mean accuracy and median wall times over seeds 1–5 at eight refinement sweeps. The reference solver here runs to a relative residual of $10^{-11}$. Its time is the cost of a diagnostic reference at much higher precision. Use [the matched-budget experiment](WalkOnProbes.md) when comparing solver speed.

| Scene | Walks per launch | WoP PSNR | WoP SSIM | RGB RMSE vs PCG | WoP + refinement | Converged PCG |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Real | 1 | 21.8242 | 0.65964 | 0.01059 | 8.2 ms | 87.4 ms |
| Real | 4 | 21.8237 | 0.65967 | 0.00438 | 14.1 ms | 85.1 ms |
| Real | 16 | 21.8237 | 0.65967 | 0.00211 | 36.8 ms | 87.5 ms |
| Plane | 1 | 16.8305 | 0.72637 | 0.00584 | 7.8 ms | 87.9 ms |
| Plane | 4 | 16.8306 | 0.72639 | 0.00243 | 12.4 ms | 89.3 ms |
| Plane | 16 | 16.8306 | 0.72638 | 0.00113 | 28.5 ms | 90.4 ms |

With default settings the studio and plane PLYs each loaded in about 6 ms. Their median graph builds took 179 and 171 ms, respectively. Projecting and compositing the original cost 22.3 and 19.7 ms per view. The comparison app runs both solves once, then renders and scores each camera. Switching between the prepared views does not solve the PDE again. Solver speedups therefore do not translate directly to frame rates.

## How the model and scores are computed

1. **Original rendering.** For fixed splats, let $A_{pi}$ be the transmittance times alpha of splat $i$ at training pixel $p$. The [renderer](../source/GaussianRenderer.cpp) reuses its compositing weights to compute $A^T(y-Ac)$ without display quantization. Starting from zero, the [fit](../source/GaussianCapture.cpp) applies ten updates $c \leftarrow \operatorname{clip}_{[0,1]}(c+D^{-1}A^T(y-Ac))$, where $D=\operatorname{diag}(A^T\mathbf{1})$. Only observed splats are updated.
2. **Color PDE.** The [restoration graph](Gaussian.md#rgb-restoration-and-its-limits) uses the fitted colors as its edge guide. A splat that barely contributes to any training image has less reliable color. Its fidelity weight $M_{ii}$ is its training support divided by mean support over the initial samples, clipped to $[0.03,10]$. Both methods solve $(M+\lambda L)u=Mc$ on the same graph. The [PCG implementation and probe walks](../source/GaussianRGB.cpp) never exchange color estimates.
3. **Evaluation.** Only after both solves does the program load or generate reference views. The [score](../source/ImageScore.cpp) uses displayed 8-bit RGB normalized to $[0,1]$. The foreground includes pixels with opacity at least 0.05 or reference RGB norm above 0.12. This counts both spill into black and missed object regions. Aggregate PSNR is $10\log_{10}(3N/\mathrm{SSE})$ after pooling all pixels across cameras.
4. **Structure.** Single-scale [SSIM](https://www.cns.nyu.edu/~lcv/ssim/) uses luminance $0.299R+0.587G+0.114B$, Gaussian 11 × 11 windows with $\sigma=1.5$, and constants $0.01^2$ and $0.03^2$. Only full windows centered on foreground count. The reported average pools all such centers. These six views per object give a small, scene-specific check. Repeated seeds measure sampling variability on the same views.
