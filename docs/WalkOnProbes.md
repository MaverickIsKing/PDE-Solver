# How many Gaussian estimates can use one trajectory?

A single path reached **9.33 Gaussian color estimates on the plane** and **8.18 on the studio part**, averaged over trajectories at 128 paths per selected splat. Independent walks and unshared probe walks each use a trajectory in one output. The shared estimator reuses the same terminal sample at the first visit to each needed graph site.

[Huang et al., sections 3–5 and Table 1](https://t7imal.github.io/projects/2026wop/) use fixed spatial probes, collect intermediate samples and reconstruct solutions for continuous PDEs. This project transfers the path-sharing idea to a **discrete Gaussian graph**. It uses two-site elimination and averages of first arrivals. [GaussPDE](https://arxiv.org/abs/2609.27264) motivates solving on Gaussian neighborhoods and editing the constant spherical harmonic coefficients. Neither paper establishes the results below.

## What sharing changed

All three estimators use the same local input, CPU workers, initial absorption term and stratified first edge. The two probe variants traverse **exactly the same paths**. The difference is which estimates get to use each path. No paths are carried over from the previous mouse event.

![Log-scale plots of median color error and CPU solve time at four sampling budgets](error-time.svg)

The table uses the editor budget of 128 paths. Each cell with time, error or memory is a median over 64 random edits. Error is RGB root mean squared error in the requested color change, before clamping or rendering.

| Scene | Estimator | RGB RMSE | Solve time | Peak buffers |
| --- | --- | ---: | ---: | ---: |
| Plane | Independent walks | 0.002249 | 0.691 ms | 16.1 KiB |
| Plane | Probes without reuse | 0.002039 | 0.752 ms | 16.1 KiB |
| Plane | **Shared probes** | **0.000945** | 0.912 ms | 463.6 KiB |
| Studio part | Independent walks | 0.002286 | 0.433 ms | 5.2 KiB |
| Studio part | Probes without reuse | 0.002202 | 0.456 ms | 5.2 KiB |
| Studio part | **Shared probes** | **0.001111** | 0.530 ms | 212.3 KiB |

**At fixed path count**, sharing reduced error relative to unshared probes in 64 of 64 plane edits and 63 of 64 studio edits. Median paired reductions were 54.1% and 50.2%. The additional bookkeeping increased latency and memory use.

**At similar observed error**, 128 shared paths and 512 unshared probe paths gave median errors of 0.000945 and 0.000946 on the plane, with times of 0.912 and 2.526 ms. On the studio model the corresponding errors were 0.001111 and 0.001089, with times of 0.530 and 1.517 ms. This descriptive comparison uses measured points from the sweep. The studio result with sharing has 2.1% higher median error. These are approximate matches of scene medians, with no per-edit accuracy guarantee.

### Count distinct recipients

| Scene | Trajectories | First entry only, mean | Full path, mean | Median | 95th percentile | Multiple recipients |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Plane | 2,758,784 | 7.67 | **9.33** | 9 | 17 | 98.94% |
| Studio part | 953,984 | 6.50 | **8.18** | 8 | 16 | 97.49% |

The [audit](../source/GaussianSharing.cpp) counts a path once for every requested RGB vector with positive reconstruction weight from that path. A revisit, another route to the same recipient or another color channel never adds an extra recipient. Most sharing comes from several nearby outputs needing the same first neighbor. Later entries reach about 1.66 additional outputs on the plane and 1.68 on the studio part.

Some contributions have very small weights. If $a_q$ is a path's total weight for output $q$, the concentration measure $(\sum_q a_q)^2/\sum_q a_q^2$ gives the number of equally weighted recipients with the same concentration. Its path averages are 6.69 and 5.98. A positive weight means the sample entered the estimate. It need not improve that individual estimate or even have a nonzero RGB value. Shared outputs are correlated. The error comparisons use complete edits as observations.

## Paired evidence

The primary score is **RGB MSE × solver milliseconds**, lower being better, at 128 paths per splat. It measures the error and time tradeoff at that budget. Divide each control's score by the shared score within the same edit. A ratio above one favors sharing. These ratios cannot be interpreted as wall-clock speedups.

| Scene | Control | Median paired ratio | Simultaneous interval | Lower score with sharing | Adjusted p |
| --- | --- | ---: | ---: | ---: | ---: |
| Plane | Independent | 4.02 | 3.69–4.51 | 63/64 | 2.82 × 10⁻¹⁷ |
| Plane | Probes without reuse | **3.82** | 3.60–4.19 | 64/64 | 4.34 × 10⁻¹⁹ |
| Studio part | Independent | 3.58 | 2.95–4.36 | 60/64 | 2.95 × 10⁻¹³ |
| Studio part | Probes without reuse | **3.43** | 2.78–4.15 | 63/64 | 2.82 × 10⁻¹⁷ |

The [statistics code](../tests/BrushStatistics.h) uses a [two-sided exact paired sign test](https://itl.nist.gov/div898/software/dataplot/refman1/auxillar/signtest.htm) against equally likely wins and losses. Ties are excluded from that test. Bonferroni correction covers four planned comparisons. For the median ratios, [binomial order statistics](https://vanderbei.princeton.edu/245/lectures/chap10.pdf#page=5) give ranks 22 and 43 of each sorted set of 64. Each interval has at least 98.75% marginal coverage, giving at least 95% simultaneous coverage under independent sampling of edits. All edits, including slow trials, remain in the data.

The evidence concerns these two fixed views, this distribution of edits and this machine. The references measure numerical fidelity to the graph equation. They do not measure photographic realism or establish an advantage over deterministic solvers.

## From walks to shared colors

1. The [renderer](../source/GaussianRenderer.cpp) picks the strongest visible pixel of each Gaussian. The [brush](../source/GaussianBrush.cpp) selects a local set $S$ and proposes a shaded, feathered RGB change $d_q$ for each selected splat. Set $d_i=0$ elsewhere. Only rows in $S$ are written back. Walks can leave $S$ and return.
2. The [graph](../source/GaussianGraph.cpp) uses mutual 10-nearest active centers. Symmetric conductances $w_{ij}$ account for covariance overlap, original color contrast, opacity, conductivity and boundary scores. The guide is fixed through painting. Each row is built on first use. The diagonal mass $m_i$ is the fitted confidence, defaulting to one on ordinary PLYs.
3. The [solver](../source/GaussianRGB.cpp) estimates the selected entries of $(M+\lambda L)u=Md$ with $\lambda=0.35$, $M=\mathrm{diag}(m_i)$ and weighted graph Laplacian $L$. Geometry, opacity and directional harmonics stay fixed during painting. The renderer recomposites affected tiles.

Write $D_i=\sum_j w_{ij}$, $b_i=m_i/\lambda$, $a_i=b_i+D_i$, $\alpha_i=b_i/a_i$ and $\beta_i=1-\alpha_i$. A non-isolated row satisfies

$$
u_i=\alpha_i d_i+\beta_i\sum_j\frac{w_{ij}}{D_i}u_j.
$$

All methods evaluate the first term exactly and stratify the remaining $n$ launches across the neighbor weights. An isolated site returns $d_i$ with no path.

**Independent walk.** After entering $j$, stop with probability $\alpha_j$ and return $d_j$, otherwise choose the next neighbor in proportion to conductance. Only the launch row receives the terminal RGB sample.

**Probe walk.** Enter the pair $\{i,j\}$ at $j$. Invert its two-row system to sum every internal bounce analytically. With $w=w_{ij}$ the following masses sum to $a_i a_j-w^2$.

| Event | Relative mass | Result |
| --- | ---: | --- |
| Absorb | $w b_i + a_i b_j$ | Return $(w b_i d_i + a_i b_j d_j)/(w b_i+a_i b_j)$. |
| Leave from $j$ | $a_i(D_j-w)$ | Choose a weighted neighbor of $j$ other than $i$. |
| Leave from $i$ | $w(D_i-w)$ | Choose a weighted neighbor of $i$ other than $j$. |

Without sharing, each terminal sample $Y_p$ goes only to its launch row. **With sharing**, let $H_j$ contain each distinct path that enters $j$ after launch, and let $c_{qj}$ count first edges from $q$ to $j$. Compute

$$
\bar Y_j=\frac{1}{|H_j|}\sum_{p\in H_j}Y_p,\qquad
\hat u_q=\alpha_q d_q+\frac{\beta_q}{n}\sum_{j:c_{qj}>0} c_{qj}\bar Y_j .
$$

At the first entry into $j$, the pair's exit is still undrawn. Given that prefix, the expected terminal value is $u_j$ for either predecessor. For each fixed $j$, the membership of a path in $H_j$ is decided before drawing its suffix. Conditional on the first-edge choices and these first entries, the mean for $j$ estimates $u_j$. A positive $c_{qj}$ guarantees at least one sample. Averaging over the first-edge strata recovers the graph row. Counting every return as a fresh independent draw would lose this first-entry argument.

The implementation keeps a chain of first visits for just the active trajectory. On termination it adds the terminal value once to each requested pool. Up to 24 fixed groups collect separate sums. The [CPU workers](../source/PDEThreads.h) claim groups dynamically and the solver reduces them in a fixed order. No full trajectory log is needed to paint. **I** requests a separate deterministic replay of the last dab for inspection.

## Reproduction and limits

Follow the [CMake instructions](../README.md#reproduce-the-experiment). The [benchmark](../tests/BenchmarkBrush.cpp) writes one record per scene, edit, path budget and method. The [recorded CSV](brush-timings.csv) contains all 1,536 records. The histogram's first integer counts trajectories reaching one recipient, its second counts those reaching two, and so on.

- **Workload.** Select a visible Gaussian uniformly with replacement in the default 512 × 512 view, choose one of four palette colors and draw a radius-12 dab on the unmodified scene. Use one seed per edit, matched across all methods and budgets. The workload seeds are 9136059 for the plane and 8731703 for the studio part. Neither scene has injected noise.
- **Reference.** A [full-graph conjugate-gradient solve](../tests/BrushReference.h) outside the timer checks $\lVert Md-(M+\lambda L)u\rVert_2/\min_i m_i\le10^{-8}$. Since $L$ is positive semidefinite, this bounds the solution error in the same norm. RMSE averages the squared errors of the three channels over the selected sites before taking the square root.
- **Time.** Apple M1, 8 GB, macOS 27.3, Apple Clang 21.0.0, CMake 4.5.1 Release, six workers. Use a common warm graph. Time the entire query including sparse indexing, allocation, tracing, pooling and reconstruction. Exclude input selection, the reference, image drawing, I/O and path logging. Randomize the initial method order and rotate it so each occupies every position once. Use the median of three times for each edit. Budget order is randomized too. Neither repeats nor paths add to the sample size.
- **Memory.** Count simultaneous allocated capacities of all solver-owned arrays, including output, lookups, counts, launch records and pools. Shared inputs, the graph, renderer, allocator bookkeeping, thread stacks and the untimed audit are excluded. These numbers are incremental working buffers. At the largest measured dab they reached 775.5 KiB on the plane and 308.9 KiB on the studio part. Memory reflects pool size and the graph neighborhood, so increasing paths need not allocate more.
- **Checks.** The two probe runs must visit identical IDs in order and reproduce their normal RGB outputs during logging. The audit verifies that reconstructed weights sum to each output's nonlocal mass. Tests also check a closed two-site solution, two outputs with one common neighbor, repeated visits, sample means over 512 seeds and one-worker versus multiworker replay.

### Loaded-scene scale check

Run `cmake --build --preset verify --target scale_brush` separately. The [generator](../tests/ScaleBrush.cpp) places scaled copies of the plane around a central plane, truncating the last copy at ten million distinct Gaussian records. All ten million projected into view, and 186,220 passed the visibility test. This is a constructed workload.

One run used 0.24 s to load and generate, 3.57 s to index and 4.21 s to prepare the camera. A 12-event, radius-4 stroke with shared probes at 128 paths took 57.2 ms on first touch and 36.4 ms with those graph rows warm, including selection and tile updates. The brush built 2,419 rows (0.0242% of the scene). Its largest solver allocation was 873 KiB. The whole process reached about 2.06 GiB maximum resident size. Building the spatial index and changing the camera still touch the full scene.

### Erasing and reflections

![A through-erase removes the right socket and its reflection](brush-studio.png)

The eraser removes Gaussian records, invalidates incident graph edges and recomputes transmittance for the affected tiles. Previously occluded splats can then appear. **M** enables a known flat floor and a reflected camera that projects the same surviving model, including directional color. The brush selects only real splats.

The mirror changes because the renderer updates visibility. The graph color equation does not infer illumination, replace missing surfaces or remove a reflection baked into captured colors. [Poirier-Ginter et al.](https://repo-sam.inria.fr/nerphys/editable-gaussian-reflections/) address the related problem of separating reflection and scene radiance for editable Gaussian scenes.
