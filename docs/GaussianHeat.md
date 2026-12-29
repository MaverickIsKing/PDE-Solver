# ST-WoP for nonuniform heat

**Case 7, method 3** solves the same Gaussian diffusion problem as WoS and the original sampled WoP. A walk can run out of time before reaching the mesh. Its position then determines the initial temperature to read. The [compact case 8 cache](SpaceTimeHeat.md) stores only the delay and boundary point after each exit, which suffices when every such position has the same initial temperature. The new interior cache also keeps the spheres along the shared path.

## Running case 7

Run `./build/PDESolver`. Accept Spot or choose **2** for the cube, choose **7** for heat and **3** for ST-WoP. Try 60 walks per probe on Spot or 23 on the cube. Press **Esc** after playback and answer **Y** to change diffusivity, end time or frame count. The terminal distinguishes building the cache from evaluating it. The final CSV includes `exact`, `estimate`, signed `error`, `starts_only` and `time`. Sensitivities and heater schedules belong to case 8.

```sh
./build/PDESolver --case heat --mesh spot --method stwop --walks 60 --out results/hotspot
./build/PDESolver --case heat --mesh cube --method stwop --walks 23 --save no
```

Use `--method wos` for the default or `--method wop` for sampled WoP. All three use [the same example](../source/HeatGaussian.cpp), including the center at the deepest sample of the selected slice, width $0.15L$ and diffusivity $\kappa=D L^2$ for longest mesh half-extent $L$. The [analytic Gaussian](Method.md#time-dependent-heat-equation) prescribes the temperature **on the boundary** and scores the solution. Only the time-zero callback supplies interior data during a solve.

## Replaying an initial field

For a single solve, set `options.sampling.method` to `PDESolver::SPACE_TIME_WALK_ON_PROBES` in `PDESolver::HeatOptions` and pass the existing `PDESolver::HeatProblem` to `solver.SolveHeat`. To retain the trajectories, use the [cache API](../source/SpaceTimeHeat.h) directly. This example cools a hot region against zero-temperature walls, then changes the initial shape and clock.

```cpp
#include "SpaceTimeHeat.h"

// Use the solver and slice from the README's cube example.
SpaceTimeHeat cache(solver, slice.points, {32, 0.0005, 1, 4},
                    SpaceTimeHeat::Storage::Interior);
PDESolver::HeatProblem field{
    [](const Vector3d& p) { return std::exp(-20 * glm::dot(p, p)); },
    [](const Vector3d&, double) { return 0.0; }
};
auto a = cache.EvaluateField(field, {0.0, 0.02, 0.2}, 0.1);
field.initial = [](const Vector3d& p) { return p.z > 0 ? 1.0 : 0.0; };
auto b = cache.EvaluateField(field, {0.01, 0.2, 0.5}, 0.3);
```

The C++ API takes **world-space** diffusivity. Use positive finite $\kappa$, finite nonnegative times in nondecreasing order and finite, thread-safe callbacks. At time zero, `initial` takes precedence even in the tolerance shell. At positive times a shell query uses `boundary` at its nearest surface point. Outputs retain query order. Changing the mesh, points, tolerance, seed or launch count requires a new cache. Changing either callback, the clock or $\kappa$ does not. The mesh can be destroyed after tracing. Replay samples inside the original probes and traverses saved steps without performing new mesh queries.

## Estimator

Let $f$ be the initial field and $g$ the Dirichlet data for $\partial_t u=\kappa\Delta u$. Use generator $\Delta$ and a budget $b=\kappa t$ in squared world units. For a query $x$ in probe $B(c,R)$, let $a=(x-c)/R$ and let $(\tau,n)$ be the first exit time and direction from that probe. The strong Markov decomposition is

$$
u(x,t)=
\mathbb E_x[f(X_b)\,\mathbf 1_{\tau>b}]
+\mathbb E_x[\mathbf 1_{\tau\le b}\,u(c+Rn,(b-\tau)/\kappa)].
$$

[HeatField.cpp](../source/HeatField.cpp) estimates the two contributions separately. This avoids a fresh conditioned walk from every query to every shared exit.

### Paths still in the probe

The first centered sphere has radius $d=R(1-\lVert a\rVert)$. Its survival probability $1-F_0(b/d^2)$ comes from the [centered exit law](SpaceTimeHeat.md#computing-the-conditional-law). Multiply this mass by samples of $f$ at positions conditioned on survival. For an off-center query, also draw a first exit clock and direction from this sphere. Follow centered WoS steps inside the probe until the budget expires or the walk reaches the probe wall. Each observation after that first exit and before leaving the probe adds its own sample of $f$. The two events are disjoint. No mesh traversal is needed here.

For a centered step of radius $d$ and elapsed fraction $z=\text{elapsed}/d^2$, the conditional radius $\rho$ in unit coordinates has CDF

$$
H_z(\rho)=
\frac{\sum_{k\ge1}e^{-(k^2-1)\pi^2 z}
 [\sin(k\pi\rho)/(k\pi)-\rho\cos(k\pi\rho)]}
{\sum_{k\ge1}(-1)^{k+1} e^{-(k^2-1)\pi^2 z}}.
$$

Integrating the [absorbing radial density](Method.md#time-dependent-heat-equation) gives this expression. The angle is uniform. Average $f$ at opposite displacements, using a direction independent of the recorded exit. [HeatRadius.cpp](../source/HeatRadius.cpp) tabulates the inverse with up to 32 modes, 2,048 radial intervals and a $241\times513$ grid in square-root time and warped probability. At $z<1/256$ it scales the first row by the free Gaussian length scale. Above $z=1$ it uses the last row. The local samples stratify the radius and use randomly shifted radical inverses for the angles and clock. A given observation uses the same random variates across changes in frame count or end time.

### Paths leaving the probe

[HeatPaths.cpp](../source/HeatPaths.cpp) traces each launch all the way to the mesh shell. It saves a boundary foot and a sequence of centered spheres with their centers, radii and accumulated times **from each step to the mesh**. A walk can record one exit per visited probe. When crossing another probe, centered steps represent the time spent inside it for earlier visits. The new visit starts after those steps. Every exit on the path refers to the same saved geometry.

The surface density relative to uniform probability is $P_a(n)=(1-\lVert a\rVert^2)/\lVert n-a\rVert^3$. Uniform launches have entry zero. For a given probe, each entry is chosen before sampling its exit. Within each tracing batch, partition visits to this probe in launch order into groups of at most 32. The balance heuristic gives an exit $n_i$ in group $G$ weight

$$
w_i=\frac{P_a(n_i)}{|G|^{-1}\sum_{j\in G}P_{a_j}(n_i)}.
$$

The mixture controls large weights from individual off-center proposals. The paired `starts_only` estimate keeps only that probe's own launches and uses $P_a(n_i)$ as their weight.

For this exit let $p=F_{a,n_i}(b/R^2)$ from the [conditional clock CDF](SpaceTimeHeat.md#what-is-integrated). Choose a probability interval $[l,h]$ with probability $h-l$. For a uniform fraction $\xi$ within it, integrate the accessible mass and sample the clock from its accessible portion,

$$
m_i=\frac{\max(0,\min(p,h)-l)}{h-l},\qquad
\tau_i=R^2 F_{a,n_i}^{-1}\!\left(l+\xi (h-l)m_i\right)\quad (m_i>0).
$$

The intervals are eighths of $[0,1]$, with extra cuts at $1/256$ and $1/32$ for early arrivals. The first launch at an off-center query uses the full interval to retain positive mass with very few walks. A fully accessible interval uses the same clock for all later frames. This integrates the arrival probability within an interval and still samples the temperature after arrival.

For the remaining budget $b-\tau_i$, binary search the saved times. If the walk is inside a step, evaluate the same conditional interior sample there. If it has reached the mesh, evaluate $g$ at the boundary foot with unused budget divided by $\kappa$. Call the resulting value $v_i$.

### Combining the estimates

Let $A,C$ be the local sums of temperature and mass over $N$ walks, and $W=\sum_iw_i$. The reported estimate is

$$
\widehat u=\frac{A/N+\sum_i w_i m_i v_i/W}
                   {C/N+\sum_i w_i m_i/W}.
$$

The positive weights preserve a constant and keep the result within the range of sampled temperatures up to roundoff. Self-normalization introduces finite-sample bias. Positions and times are correlated across frames and queries, so error analysis treats an entire seed as a replicate. The mesh tolerance, kernel lookup tables and stopping a probe-local walk within $10^{-6}$ of its unit wall introduce numerical error. A crossing of a subsequent probe samples its last direction from the Poisson law and drops the remaining clock, whose conditional mean is at most $3.34\times10^{-7} R^2$. These approximations matter when targeting much smaller errors or very abrupt data.

## Validation beyond the Gaussian

On the bundled cube, [field tests](../tests/TestHeatField.cpp) use zero boundary data and the initial condition $\prod_{j=1}^3\cos(\pi x_j/2)$. The exact solution multiplies this field by $\exp(-3\pi^2\kappa t/4)$. RMSE over six positive times fell from 0.03458 at 8 launches to 0.00502 at 384. Every initial sample was checked against the cube bounds.

A second test replays a signed step along two different axes with the same trajectories. The exact evolution and prescribed wall data are $\operatorname{erf}(x_j/(2\sqrt{\kappa t}))$. At 2,048 launches, RMSE was 0.00674 and the largest absolute error was 0.02387. The [kernel tests](../tests/TestHeatBall.cpp) found a maximum sampled radius CDF discrepancy of $5.61\times10^{-5}$ and a second-moment discrepancy of $3.24\times10^{-5}$, rounded up. These checks give numerical evidence at the tested inputs.

## Matched accuracy

The target for each mesh is the error of the default **128 WoS walks per point**. Both WoP methods count launches per probe. The comparison uses the current [sampled WoP](../source/HeatProbes.cpp) and [WoS](../source/HeatSolver.cpp) implementations. Both baselines already reuse each walk over all frames.

The midpoint slice has 80 × 80 pixels, 2,314 interior queries on Spot and 5,776 on the cube. Runs use the case 7 defaults $D=0.1$, $T=0.2$ and $\varepsilon=0.0005$. The animation has 61 equally spaced frames. The snapshot run keeps only the initial and final times.

### Time at the WoS error

Times are in seconds. The WoS column is measured. The other two columns interpolate between measured launch budgets. Ratios compare cold solve times and include 95% seed bootstrap intervals in brackets. Matching the last frame of an animation still charges for computing the whole animation.

| Mesh and target | RMSE | WoS | WoP | ST-WoP | WoS / ST-WoP | WoP / ST-WoP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Spot, animation | 0.007067 | 1.258 | 2.997 | 0.686 | 1.83× [1.70, 2.10] | 4.37× [3.96, 4.90] |
| Cube, animation | 0.003939 | 1.735 | 8.966 | 0.498 | 3.49× [3.22, 3.76] | 18.02× [16.65, 19.34] |
| Spot, last frame | 0.007911 | 1.258 | 2.748 | 0.672 | 1.87× [1.73, 2.08] | 4.09× [3.62, 4.31] |
| Cube, last frame | 0.004749 | 1.735 | 7.876 | 0.574 | 3.02× [2.70, 3.43] | 13.72× [12.96, 14.63] |
| Spot, snapshot only | 0.007911 | 0.844 | 1.140 | 0.272 | 3.10× [2.93, 3.22] | 4.19× [3.81, 4.67] |
| Cube, snapshot only | 0.004749 | 0.403 | 2.218 | 0.199 | 2.02× [1.92, 2.10] | 11.12× [10.47, 11.69] |

For the animation target, the estimated budgets were 156.9 WoP and 59.7 ST-WoP walks per probe on Spot, and 174.7 and 23.1 on the cube. For the final-time target these changed to 130.6 and 61.1 on Spot, and 154.5 and 27.4 on the cube. The [snapshot runs](gaussian-snapshot.csv) matched the final RMSE and path counts of their 61-frame counterparts in all 216 comparisons.

### Whole walk counts for the CLI

Rounding the animation estimates to integer counts and running **six new seeds** (1001–1006) gave the following [direct measurements](gaussian-confirmation.csv). Both probe methods were within 1.6% of WoS in pooled RMSE on each mesh. These are separate timings from the interpolation study.

| Mesh | Method | Walks | Animation RMSE | Difference from WoS | Median cold solve |
| --- | --- | ---: | ---: | ---: | ---: |
| Spot | WoS | 128 | 0.007045 | — | 1.141 s |
| Spot | WoP | 157 | 0.007140 | +1.35% | 2.909 s |
| Spot | ST-WoP | **60** | 0.007031 | −0.20% | **0.587 s** |
| Cube | WoS | 128 | 0.003937 | — | 1.526 s |
| Cube | WoP | 175 | 0.003997 | +1.54% | 8.075 s |
| Cube | ST-WoP | **23** | 0.003978 | +1.05% | **0.485 s** |

At these budgets the median ST-WoP cache payload was **53.69 MB on Spot** and **34.58 MB on the cube**, plus the shared tables. Once built, the median evaluation took 0.443 s and 0.404 s respectively. A time edit still evaluates the nonuniform initial temperature at interior samples. It saves only the mesh tracing and setup work.

### Measured budgets

The [61-frame CSV](gaussian-heat.csv) contains all 216 runs. Here are actual measurements near the animation target. The estimates for both probe methods are correlated across points and times. The starts-only column uses the same trajectories and omits intermediate exits when estimating the field.

| Mesh | Method | Walks | Animation RMSE | Starts only | Final RMSE | Cold s | Replay s | Cache MB |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Spot | WoS | 128 | 0.007067 | — | 0.007911 | 1.258 | — | — |
| Spot | WoP | 154 | 0.007136 | 0.009598 | 0.007247 | 2.951 | — | — |
| Spot | ST-WoP | 62 | 0.006941 | 0.010390 | 0.007837 | 0.662 | 0.493 | 55.72 |
| Cube | WoS | 128 | 0.003939 | — | 0.004749 | 1.735 | — | — |
| Cube | WoP | 168 | 0.004011 | 0.005955 | 0.004532 | 8.661 | — | — |
| Cube | ST-WoP | 21 | 0.004229 | 0.005550 | 0.005649 | 0.460 | 0.381 | 31.54 |
| Cube | ST-WoP | 28 | 0.003377 | 0.004583 | 0.004681 | 0.585 | 0.490 | 42.00 |

These timings are sensitive to system load. For example, on Spot the median for 56 ST-WoP launches was 0.725 s, higher than the 62-launch median. Treat small differences between nearby settings cautiously. The comparison measures these implementations together with their sampling and variance reduction choices. It does not isolate a speedup attributable solely to path reuse.

### Measurement procedure

* **Animation RMSE** pools squared errors over the 60 positive times, all interior queries and all 12 held-out seeds. The known initial frame contributes no samples.
* **Final RMSE** pools only $t=0.2$. This is the error printed for the saved frame. The animation and snapshot produce the same final estimates for a fixed seed and budget.
* **Cold solve time** is the median of per-seed solve times. For ST-WoP each run is charged a full measured kernel setup, cache trace and first evaluation. Table construction happens once per benchmark process, and the CSV repeats that cost in `setup_s`. `seconds` excludes that cost. All methods exclude mesh loading, slice selection, reference evaluation for scoring, playback and output. Evaluating prescribed boundary data during the solve counts.
* **Replay time** includes the local walks inside probes and all temperature evaluations. It excludes building the saved trajectories. `cache_bytes` counts the retained geometry payload without allocator overhead, unused capacity, output fields or about 5.10 MB of shared lookup tables.

The CSV's `paths` count is the number of launches. `reused` counts extra probe exits. `steps` is a diagnostic specific to each solver. For ST-WoP it counts recorded centered steps and the local continuation steps after the first sub-ball. It excludes clock lookups and evaluations of the initial and boundary functions.

The pilots used seeds 201–203 and 211–216. Counts were fixed before validation on seeds 1–12. The [driver](../benchmarks/compare_gaussian.py) rotates budgets over groups of three seeds and [GaussianBenchmark](../benchmarks/GaussianBenchmark.cpp) rotates method order within each group. The measurements use a Release build on macOS arm64, AppleClang 21, eight workers.

For each probe method find two neighboring measured counts bracketing the target. Interpolate **mean squared error** linearly in $1/N$ between them, then interpolate median seconds linearly in $N$. This is a local approximation to a Monte Carlo error curve. Fractional counts and matched times are estimates. The raw data give measured times at integer budgets. For the 95% percentile intervals, resample entire seeds with replacement 2,000 times, keeping all methods and budgets paired, and redo the matching. Intervals describe variation across these seeds and timing runs on this machine. They omit systematic interpolation error and hardware variation.

### Reproduce the comparison

```sh
cmake -S . -B build/gaussian -DCMAKE_BUILD_TYPE=Release -DBUILD_PDE_PREVIEW=OFF -DBUILD_PDE_BENCHMARKS=ON
cmake --build build/gaussian --parallel
(cd build/gaussian && ctest --output-on-failure)

# One comparison, in the order mesh, size, frames, first seed, seed count,
# workers, walks per point for WoS, walks per probe for WoP and ST-WoP.
./build/gaussian/GaussianBenchmark spot 80 61 1 3 8 128 154 62

# Independent check at the rounded animation budgets.
./build/gaussian/GaussianBenchmark spot 80 61 1001 6 8 128 157 60
./build/gaussian/GaussianBenchmark cube 80 61 1001 6 8 128 175 23
```

A zero walk count skips that method in the benchmark. The solver itself always requires positive counts. The optional Python 3 script uses only the standard library. Read saved measurements immediately or write a new CSV by adding `--run`. The script creates a new file and leaves existing results intact.

```sh
python3 benchmarks/compare_gaussian.py docs/gaussian-heat.csv
python3 benchmarks/compare_gaussian.py docs/gaussian-snapshot.csv
python3 benchmarks/compare_gaussian.py build/gaussian/animation.csv --run build/gaussian/GaussianBenchmark
python3 benchmarks/compare_gaussian.py build/gaussian/snapshot.csv --run build/gaussian/GaussianBenchmark --frames 2
```
