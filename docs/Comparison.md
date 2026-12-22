# Do the rendered views improve?

**Slightly, on these two examples.** On six photographs of the socket block, the WoP result reduced foreground RGB mean squared error by **0.79%**. Five cameras improved. Camera 0412 lost 0.018 dB. The plane improved by **0.34%** against six independently ray-traced views. The deterministic solver gave nearly the same result. The improvement comes from the graph regularization. Walk on Probes is one way of computing it.

## Run the comparison

Launch **PDESolver** from CMake Tools. Choose **4** for the real object or **5** for the plane. Press **Enter** to accept case **11** and the defaults. The application fits the base colors, solves the PDE twice and opens MiniFB on the first camera. No scene download, CUDA, training framework or external image processor is needed.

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

## What the two examples measure

![Original fitted Gaussians and WoP compared with a separate Canon photograph](studio-comparison.png)

**Studio socket block.** The [T-LESS subset](../scenes/mesh/studio/README.md) contains an industrial part, its CAD mesh, registered Canon photos and camera poses. The fit uses 17 views. Three separate development views informed the sampling density and color weighting. Six further views are reserved for measurement. All 26 photos, including the development set, are versioned. The labels below are original camera IDs. The split belongs to this experiment.

![The original propeller plane and a ray-traced reference](plane-comparison.png)

**Propeller plane.** The [original aircraft](../scenes/mesh/plane-README.txt) uses 18 generated training views. A [CPU ray query through the triangle BVH](../source/PlaneViews.cpp) computes colors at each intersection with a fixed key light, shadows and reflections. Six different angles have 2 × 2 supersampled references. The thin propeller, stripes and moving canopy highlight test details that a fixed, view-independent color per splat cannot always reproduce.

Both runs use **known geometry**. The model starts with 90,000 oriented ellipses sampled on the mesh. After dropping splats with zero training visibility, the socket block has 89,729 splats and the plane has 89,913 in this build. The CPU fits RGB only. Positions, scales, rotations and opacity stay fixed. This measures color regularization for a compact reconstruction. It does not establish a gain for fully optimized, view-dependent 3DGS scenes. No synthetic noise is injected in either comparison.

## Scores with the default settings

The tables use seed 1, 64 walks per probe, smoothing strength 0.35, and 380 × 380 images. Higher PSNR and SSIM are better. Each method uses identical geometry, visibility, camera poses and references.

| Scene | Method | Foreground PSNR | Foreground SSIM | Full-frame PSNR |
| --- | --- | ---: | ---: | ---: |
| Real | Original 3DGS | 21.7864 dB | 0.65479 | 27.2789 dB |
| Real | PCG | 21.8237 dB | 0.65968 | 27.3157 dB |
| Real | WoP | 21.8209 dB | 0.65949 | 27.3129 dB |
| Plane | Original 3DGS | 16.8158 dB | 0.72076 | 24.7352 dB |
| Plane | PCG | 16.8306 dB | 0.72637 | 24.7500 dB |
| Plane | WoP | 16.8305 dB | 0.72626 | 24.7499 dB |

| Studio camera | Original PSNR | PCG PSNR | WoP PSNR | WoP gain over original |
| --- | ---: | ---: | ---: | ---: |
| 0353 | 22.329 | 22.367 | 22.365 | +0.036 dB |
| 0153 | 20.512 | 20.545 | 20.544 | +0.032 dB |
| 0246 | 21.033 | 21.105 | 21.101 | +0.068 dB |
| 0317 | 22.220 | 22.274 | 22.270 | +0.050 dB |
| 0412 | 22.271 | 22.254 | 22.253 | −0.018 dB |
| 0443 | 23.283 | 23.302 | 23.296 | +0.012 dB |

The full [studio scores](studio-views.csv) and [plane scores](plane-views.csv) include each view's foreground count and full-frame result. The plane improved in six of six views. Differences above use unrounded scores.

## Accuracy and computation time

Apple M1, Apple Clang 21, Release build, six CPU workers. Each row gives the mean accuracy and median wall times for seeds 1–5. The last two columns isolate the two solves after building the graph. The PCG implementation can process up to three independent RGB channels concurrently. The WoP estimator parallelizes the paths and shares them across channels.

| Scene | Walks per probe | WoP PSNR | WoP SSIM | Splat RGB RMSE vs PCG | WoP | PCG |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Real | 16 | 21.8205 | 0.65891 | 0.02700 | 101 ms | 387 ms |
| Real | 64 | 21.8217 | 0.65943 | 0.01301 | 192 ms | 403 ms |
| Real | 256 | 21.8239 | 0.65966 | 0.00645 | 508 ms | 402 ms |
| Plane | 16 | 16.8294 | 0.72614 | 0.01595 | 87 ms | 390 ms |
| Plane | 64 | 16.8305 | 0.72632 | 0.00766 | 144 ms | 465 ms |
| Plane | 256 | 16.8307 | 0.72637 | 0.00381 | 340 ms | 387 ms |

At 64 walks the median real-scene fit took 1.414 s. Projecting and compositing the original cost 22.2 ms per view. Applying the PDE adds one graph build (327 ms) and one solve (192 ms for WoP or 403 ms for PCG) before rendering the new colors. The comparison program runs both solves. These costs are separate from loading the test photos and computing scores.

With one worker, the real-scene medians over seeds 1–3 were 652 ms for WoP and 1,199 ms for PCG at 64 walks. The plane medians were 421 ms and 1,063 ms. Times vary by hardware and scheduling. PCG targets a relative residual of $10^{-11}$, while WoP uses a finite path budget. The timings describe these settings at **different numerical accuracies**. Increasing the budget fourfold roughly halves the RGB error against PCG. Small Monte Carlo deviations can land slightly closer to a particular photo than PCG does.

## How the model and scores are computed

1. **Original rendering.** For fixed splats, let $A_{pi}$ be the transmittance times alpha of splat $i$ at training pixel $p$. The [renderer](../source/GaussianRenderer.cpp) reuses its compositing weights to compute $A^T(y-Ac)$ without display quantization. Starting from zero, the [fit](../source/GaussianCapture.cpp) applies ten updates $c \leftarrow \operatorname{clip}_{[0,1]}(c+D^{-1}A^T(y-Ac))$, where $D=\operatorname{diag}(A^T\mathbf{1})$. Only observed splats are updated.
2. **Color PDE.** The [restoration graph](Gaussian.md#rgb-restoration-and-its-limits) uses the fitted colors as its edge guide. A splat that barely contributes to any training image has less reliable color. Its fidelity weight $M_{ii}$ is its training support divided by mean support over the initial samples, clipped to $[0.03,10]$. Both methods solve $(M+\lambda L)u=Mc$ on the same graph. The [PCG reference](../source/GaussianGraph.cpp) and [probe walks](../source/GaussianProbes.cpp) never exchange color estimates.
3. **Evaluation.** Only after both solves does the program load or generate reference views. The [score](../source/ImageScore.cpp) uses displayed 8-bit RGB normalized to $[0,1]$. The foreground includes pixels with opacity at least 0.05 or reference RGB norm above 0.12. This counts both spill into black and missed object regions. Aggregate PSNR is $10\log_{10}(3N/\mathrm{SSE})$ after pooling all pixels across cameras.
4. **Structure.** Single-scale [SSIM](https://www.cns.nyu.edu/~lcv/ssim/) uses luminance $0.299R+0.587G+0.114B$, Gaussian 11 × 11 windows with $\sigma=1.5$, and constants $0.01^2$ and $0.03^2$. Only full windows centered on foreground count. The reported average pools all such centers. These six views per object give a small, scene-specific check. Repeated seeds measure sampling variability on the same views.
