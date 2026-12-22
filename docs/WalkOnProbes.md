# When does Walk on Probes pay off?

**Use it when you need a few values from an existing graph.** For 128 queries spread over each scene, pure Walk on Probes (WoP) was **6.4× faster on the studio part and 14.1× faster on the plane** than our multithreaded, full-graph preconditioned conjugate gradient (PCG) solver. Both methods met the same RGB error limit. At 4,096 queries PCG won on both. A full PCG solve can answer subsequent queries for the same right-hand side by lookup.

These are CPU solve times. Constructing the same graph once took **205 ms** and **173 ms**, respectively, in this run. Counting that setup, the 128-point savings fall to about **3.5%** and **5.6%**. Loading, display, image scoring and rendering are separate. For visual quality see the [held-out views](Comparison.md).

## What the papers support

- A walk reaching an intermediate location still has useful information about the solution there. Huang, Zhu, Fang and Liu place fixed spherical probes and reconstruct nearby values from the exits. Comparing their full estimator with launch samples alone, the relative mean squared error at equal time fell by **14.5×** for Lock at about 30 seconds and **4.4×** for Gear at about 122 seconds. Their comparison concerns sample reuse in continuous problems. Their tables do not measure a speedup over PCG. Keeping path history also costs memory. [Original WoP paper, tables 1–2 and sections 5–6](https://t7imal.github.io/projects/2026wop/paper.pdf#page=8)
- Selective evaluation and parallel sampling are useful even without probe reuse. A local cache can also spread information between neighboring estimates. [Monte Carlo Geometry Processing](https://www.cs.cmu.edu/~kmcrane/Projects/MonteCarloGeometryProcessing/), [Boundary Value Caching for Walk on Spheres](https://research.nvidia.com/publication/2023-08_boundary-value-caching-walk-spheres)
- The [variable-coefficient paper](https://arxiv.org/abs/2201.13240) develops a continuous PDE approach using volumetric sampling. Case 9 explores that approach. [GaussPDE](https://arxiv.org/abs/2609.27264) instead builds a computational domain on active splats and evolves a scalar field. Case 11 adapts this graph to **RGB regularization**. Its edge probes, confidence weights, cache and refinement are project-specific.

**Mesh-free here means no triangles at run time.** Both solvers read the same fitted Gaussian PLY, use its per-splat training confidence and build the same weighted graph. Neither requires a surface mesh to evaluate the PDE. The original meshes were used to prepare these examples. This experiment still discretizes the field on splats.

## Matched accuracy

An Apple M1 ran the Release build with Apple Clang 21 and six CPU workers. Both methods use [the renderer-style work queue](../source/PDEThreads.h). All scene data is local. The [benchmark](../tests/BenchmarkSolvers.cpp) only reads the two fitted PLYs.

1. Solve $(M+0.35L)x=My$ to relative residual $10^{-11}$ per channel using [scalar PCG](../source/GaussianGraph.cpp). Check the converged [packed RGB implementation](../source/GaussianRGB.cpp) against it. The reference stays outside the timings and never contributes a color to a walk.
2. Score root mean squared error across the **requested splats and three RGB channels** before clamping or rendering. The limits are **0.012936** for the studio part and **0.007618** for the plane, based on the best of five seeds in the earlier 64-walk comparison. The tighter full test uses **0.001** for both. Equal thresholds allow different achieved errors.
3. Select the first PCG iteration count that meets each limit, including zero if the input already suffices. PCG processes all rows in parallel, traverses the graph once for all three channels, and uses separate channel coefficients. The baseline is global PCG. A restricted-domain solver or a previously cached PCG solution could change the result.
4. Use pilot seeds to select a fixed walk and sweep budget for each workload, then evaluate separate timed seeds. The 1,024 and 4,096 point surveys use 96 walks per query because their pooled errors varied less across seeds. Warm up both methods, then alternate their order in **20 paired runs** with seeds **1001–1020**. Time the entire solve including any cache, thread launches and refinement. Both methods receive the same input and prepared graph. Query selection, budget calibration and validation are excluded for both. Times below are medians. Every listed stochastic run met its error limit.

### Pure WoP on requested rows

The survey takes one midpoint per equal interval of the spatial k-d tree order. The brush selects the 128 nearest centers to the middle of the bounding box. Both use geometry alone. There is no global refinement in these rows.

| Model | Requested rows | Walks per row | PCG steps | PCG ms | WoP ms | PCG RMSE | Worst WoP RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Studio | 128 scattered | 128 | 8 | 8.86 | 1.38 | 0.010603 | 0.010362 |
| Plane | 128 scattered | 128 | 8 | 11.11 | 0.79 | 0.006251 | 0.006447 |
| Studio | 1,024 scattered | 96 | 7 | 8.18 | 6.81 | 0.011733 | 0.011384 |
| Plane | 1,024 scattered | 96 | 6 | 8.14 | 4.17 | 0.007529 | 0.006491 |
| Studio | 4,096 scattered | 96 | 7 | 7.95 | 26.01 | 0.011584 | 0.010861 |
| Plane | 4,096 scattered | 96 | 7 | 9.80 | 15.77 | 0.006337 | 0.006342 |
| Studio | 128 brush | 128 | 1 | 1.74 | 0.34 | 0.002536 | 0.001991 |
| Plane | 128 brush | 320 | 11 | 14.64 | 3.59 | 0.007374 | 0.006077 |

The plane brush sits in an area where paths are relatively long. About 44% reached an already estimated row. At the same walk count, caching reduced median solve time from 5.45 to 3.59 ms and mean RMSE from 0.00677 to 0.00550. On the studio brush only 14% reused a row. The extra synchronization increased time from 0.18 to 0.34 ms. Widely separated queries mostly benefit from avoiding work elsewhere.

### Full-scene results

| Model | Estimator | Walks × rows | Sweeps | PCG steps | PCG ms | Estimator ms | PCG RMSE | Worst estimator RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Studio | Pure WoP | 40 × 89,729 | 0 | 7 | 8.06 | 75.59 | 0.011710 | 0.010881 |
| Plane | Pure WoP | 48 × 89,913 | 0 | 7 | 8.09 | 62.67 | 0.006478 | 0.006167 |
| Studio | Default hybrid | 1 × 89,729 | 8 | 7 | 7.90 | 8.64 | 0.011710 | 0.010979 |
| Plane | Default hybrid | 1 × 89,913 | 8 | 7 | 7.94 | 7.50 | 0.006478 | 0.006487 |
| Studio | Tighter hybrid | 1 × 89,729 | 21 | 17 | 18.81 | 17.12 | 0.000951 | 0.000879 |
| Plane | Tighter hybrid | 1 × 89,913 | 18 | 15 | 17.02 | 15.19 | 0.000944 | 0.000805 |

The default hybrid was faster in 4 of 20 studio pairs and 13 of 20 plane pairs. The tighter hybrid won 18 and 20 pairs. Small differences depend on CPU scheduling. **Refinement alone** from the original colors also passed the default limits in 5.32 and 5.06 ms. The dense results do not establish a unique Monte Carlo advantage. In the sparse tests pure WoP answers only the requested rows.

With one CPU worker the 128 scattered queries took 6.87 ms and 3.01 ms versus PCG's 23.51 ms and 20.08 ms. The full default hybrid took 27.46 ms and 22.18 ms versus PCG's 20.54 ms and 17.83 ms. The one-worker check uses the first six seeds. The [paired measurements](solver-timings.csv) include the controls without reuse and without walks.

## Run it

In CMake Tools, build **compare_solvers** in Release. It prints the matched budgets, medians, worst errors and pass flags, then writes `solver-timings.csv` in the build directory. Change `BENCHMARK_WORKERS` at configure time to select a different budget. The optional `BenchmarkSolvers` executable accepts the model directory, CSV path, worker count and trial count in that order.

```sh
cmake --build build --config Release --target compare_solvers
```

For a local edit or measurement, call `QueryRGB` with graph indices. Map through `GetNodes()[i].splat` to reach the original model. The returned estimates follow the requested order, including duplicates.

```cpp
GaussianGraph graph(scene, workers, GaussianGraph::Guidance::RESTORATION, confidence);
GaussianGraph::RGB input;
for (const auto& node : graph.GetNodes())
    input.emplace_back(scene.splats[node.splat].BaseColor());

const PDESolver::Options options{PDESolver::WALK_ON_PROBES, 128, 0.0005, 1};
const auto result = graph.QueryRGB(input, 0.35, options, selectedRows, workers);
```

The graph incorporates the observed colors. Rebuild it if the guides, geometry or confidence change. Changing only the requested indices requires no rebuild. The [algorithm notes](Gaussian.md#edge-probes-for-calibrated-color) describe the pair inverse and optional refinement.
