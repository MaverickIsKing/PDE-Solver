# Local color editing with Walk on Probes

A brush movement changes a small set of splat colors. A solver that computes the entire model would revisit roughly 90,000 splats each time. Here the [brush](../source/GaussianBrush.cpp) requests values only at the affected splats. Walks can cross the selection boundary and sample the full graph. Only the selected base colors change.

![The editor shows the original studio part and the same part with blue and red markings around two sockets](brush-studio.png)

## Paint a stroke

Run **PDESolver** without arguments. Accept **5** for the [plane](../scenes/mesh/plane-README.txt) or choose **4** for the [studio part](../scenes/mesh/studio/README.md), then accept **edit**. Scroll over the right view to change the radius. Drag there to paint. The left view stays unpainted. Drag on the left to inspect both views from the same angle.

The model comes directly from a 3DGS PLY. The bundled splats were fitted offline with known geometry. Editing needs no triangles, source photos, training process or internet access. It uses a discrete neighborhood graph. Custom PLYs can omit the training confidence and use uniform fidelity.

## What the solver does

1. **Pick the visible surface.** For each camera, the [renderer](../source/GaussianRenderer.cpp) records the pixel with the largest front-to-back contribution $T\alpha$ for each active Gaussian. It excludes peaks below 0.02. An index of 16 × 16 pixel bins lets the brush find visible peaks along the whole pointer segment.
2. **Form a local color change.** The requested change $d_i$ points from the current base color to the chosen hue shaded by the original luminance. The brush fades the outer 35% of its radius. Outside the selection $d_i=0$. Each movement supplies a fresh right-hand side, so looking up the previous solution would give stale colors.
3. **Estimate the change.** The screened graph equation is $(M+0.35L)u=Md$, where $M$ measures observation confidence and $L$ is the edge-aware graph Laplacian built from the original appearance. [QueryRGB](../source/GaussianRGB.cpp) starts 128 walks per selected, connected splat. Each walk handles RGB together. Two-node probes sum internal bounces analytically, and later walks can reuse completed estimates. Workers follow the [renderer’s CPU loop](../source/PDEThreads.h). The live editor runs pure graph WoP, with no global refinement or PCG.
4. **Update the image.** Add $u_i$ only to selected splats. Keep geometry, opacity and directional harmonics unchanged. Recompose every tile touched by their footprints. A footprint can extend past the cursor, particularly on coarse models. The [tests](../tests/TestBrush.cpp) check pixel equality against a full redraw, hidden layers, undo and camera changes.

The guide stays fixed through a session. The renderer rebuilds visibility when the camera moves. **Z** undoes one whole drag, including overlapping segments. **Esc** returns to the terminal. Saving is optional. It exports the current view as a BMP and the edited model as a PLY, preserving training confidence where supplied.

## How fast is a brush update?

Apple M1, Apple Clang 21, Release, six CPU workers. The table compares one implementation of local WoP against full-graph, Jacobi-preconditioned conjugate gradient (PCG) on the same graph, input and requested colors. Times are median milliseconds per pointer event. Speedups use unrounded medians.

| Scene | Selected splats | WoP | Full PCG | Solve speedup | WoP with selection and redraw | 95th percentile with redraw |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Studio part | 123–289 | 1.226 | 4.923 | **4.01×** | 1.316 | 1.543 |
| Plane | 44–423 | 0.547 | 1.723 | **3.15×** | 0.671 | 0.784 |

The shared graph, initial camera, visibility index and first image took **248 ms** on the studio part and **203 ms** on the plane after loading the PLY. These are one-time setup costs. The editor timing covers the brush call through pixel updates and excludes window presentation, file I/O and undo.

| Scene | Worst WoP RMSE | Worst PCG RMSE | PCG iterations per event |
| --- | ---: | ---: | ---: |
| Studio part | 0.005488 | 0.007288 | 3, 4, 6, 5, 4, 3, 4 |
| Plane | 0.001641 | 0.002787 | 1, 1, 1, 1, 1, 1, 1 |

Every pair met **2/255 (0.007843)** RGB RMSE against an independent converged per-channel solve. This measures numerical accuracy of the requested changes before clamping. It says nothing about the artistic quality of a stroke. The [held-out camera test](Comparison.md) answers a separate question about the original rendering.

The advantage comes from evaluating a small request on a graph that is already available. For full-model pure walks, PCG won the earlier comparison preserved in Git commit `135409b`. A PCG implementation specialized for local changes could narrow or reverse this difference. The benchmark makes no comparison to such an implementation.

### Reproduce the measurement

The [benchmark](../tests/BenchmarkBrush.cpp) uses a press and six evenly spaced drag events over each 512 × 512 image, with coordinates measured from the top left. The red studio stroke goes from (268, 330) to (267, 397) at radius 16. The red stripe across the near wing goes from (230, 356) to (332, 315) at radius 10. The screenshots show additional example strokes.

For each event, replay the stroke with seed 1 and freeze its input before comparing the two solvers. Select the first global PCG iteration count meeting the limit, checking the input first. After warmup, alternate solver order over 20 trials with WoP seeds 1001–1020. Exclude accuracy checks and PCG budget selection. Time complete seed-1 editor updates separately over 20 replays. The [280 paired records](brush-timings.csv) include both measurements.

```sh
cmake --preset verify
cmake --build --preset verify --target compare_brush
```

In CMake Tools, choose **verify** then build **compare_brush**. The target writes `build/verify/brush-timings.csv`. Set `BENCHMARK_WORKERS` to change the worker count. For CMake 3.16–3.20, configure a separate Release directory using `-DBUILD_TESTING=ON` and build the same target there.

To make a headless single dab, use the application directly. The four swatches use numbers 1 through 4.

```sh
./build/PDESolver --case edit --mesh plane --brush 276,330,10 --color 1 --out results/wing
```

## Relation to the papers

[Huang, Zhu, Fang and Liu](https://t7imal.github.io/projects/2026wop/paper.pdf#page=8) use probes to recover information from intermediate walk locations. Their equal-time comparison isolates the benefit of reusing samples in continuous problems. The speedups above are measurements of this project's [discrete two-node probes](Gaussian.md#edge-probes-for-calibrated-color).

[Monte Carlo Geometry Processing](https://www.cs.cmu.edu/~kmcrane/Projects/MonteCarloGeometryProcessing/) describes evaluating solutions where they are needed. [Boundary Value Caching](https://research.nvidia.com/publication/2023-08_boundary-value-caching-walk-spheres) explores sharing estimates across nearby queries. [GaussPDE](https://arxiv.org/abs/2609.27264) motivates the splat graph. The local RGB brush and its visibility rule are specific to this project.
