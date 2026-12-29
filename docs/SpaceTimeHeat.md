# Space-time Walk on Probes

The question behind this experiment is whether we can share a **boundary response** across nearby points, observation times and edits to the heater. Choose problem **8** and method **3** in the terminal. Use the bundled cube for an analytic comparison, or Spot for a curved boundary. The [measurements](#measurements) include the cost of tracing and of evaluating the stored paths.

For **problem 7** or a spatially varying initial temperature, see [ST-WoP for nonuniform heat](GaussianHeat.md). That mode retains the spheres along each path and samples the interior temperature when time runs out. The compact boundary cache described below remains the default for problem 8.

## Problem and API

We solve $\partial_t u=\kappa\Delta u$ in a fixed, closed 3D domain with constant $\kappa>0$, a uniform initial value $b$ and a sequence of Dirichlet changes

$$
u(Y,t) = b + \sum_j g_j(Y)\,\mathbf{1}_{t\ge\theta_j}.
$$

Each jump has a nonnegative time and a signed spatial amplitude. A pulse is a positive change followed by its negative. The two changes can also have different spatial profiles. A uniform shift of the initial and boundary temperatures needs no new paths. Use [`EvaluateField` with `Storage::Interior`](GaussianHeat.md#replaying-an-initial-field) for arbitrary initial fields or continuous boundary functions. [`SolveHeat`](../source/PDESolver.h) accepts those functions for all three heat methods.

```cpp
#include "SpaceTimeHeat.h"

// solver and slice come from the existing mesh example in the README.
SpaceTimeHeat cache(solver, slice.points, {64, 0.0005, 1, 6});
SpaceTimeHeat::Problem heater;
heater.jumps = {
    {0.02, [](const Vector3d& p) { return  0.5 * (1 + p.z); }},
    {0.14, [](const Vector3d& p) { return -0.5 * (1 + p.z); }}
};
auto a = cache.Evaluate(heater, {0, 0.05, 0.11, 0.2, 0.4}, 0.5, true);
heater.jumps[1].time = 0.24;
auto b = cache.Evaluate(heater, {0.1, 0.25, 0.4}, 0.3);
```

The API takes diffusivity in squared **world** units per unit time. The terminal multiplies normalized diffusivity by the square of the longest half-extent. Times must be finite, nonnegative and nondecreasing. The two returned fields `frames[f].values` and `frames[f].startsOnly` retain input query order. With the fourth argument set to `true`, `rate[f][q]` and `diffusivityDerivative[f][q]` contain the full estimate's derivatives.

The cache owns all data needed for playback. The mesh and points need to live only through construction. Change the mesh, query positions, tolerance or launch sample set by constructing a new cache. A constant number of entries per recorded exit replaces the sampled list of sphere jumps. `GetStats().bytes` counts the logical payload, excluding vector spare capacity, allocator overhead, temporary work, output fields and the shared kernel table. Tracing to the surface can cost more than stopping at a short time horizon, especially for very few early frames.

## What is integrated

Let a probe have center $c$ and radius $R$. For a query $x$ use $a=(x-c)/R$, $r=\lVert a\rVert\le0.6$, exit direction $n$, and $\mu=a\cdot n/r$. At $r=0$ any cosine gives the same law. The exit density relative to **uniform surface probability** is

$$
P_a(n)=\frac{1-r^2}{\lVert n-a\rVert^3}.
$$

The direction and exit time are generally dependent. Write $F_{r,\mu}(z)$ for the conditional exit-time CDF in a unit ball with generator $\Delta$, given the direction $n$. The time scale differs by a factor of two from the conventional Brownian generator $\tfrac12\Delta$. For background on the joint law see [Hamana and Matsumoto, Brownian Hitting to Spheres](https://arxiv.org/abs/2301.03756).

[HeatPaths.cpp](../source/HeatPaths.cpp) launches directions uniformly, follows the path to the mesh tolerance shell and records its projected boundary point $Y$. Each visited probe supplies an exit with proposal density $q$ and a remaining delay $S$ **after** that exit. A centered sphere of radius $d$ contributes $d^2\tau$ to the delay, with $\tau$ sampled at unit diffusivity. No observation horizon or material diffusivity enters the cache.

On the first visit to each other eligible probe the walk chooses the exit using the Poisson density at the entry point. It samples the corresponding conditional clock by inverse CDF for use by earlier probes. This clock is excluded from the newly recorded suffix. Summing the segment durations in reverse order avoids subtracting nearly equal large times. A later return to the same probe takes an ordinary centered step. Recording is decided before sampling the exit. For each target probe a launch contributes at most one suffix.

[SpaceTimeHeat.cpp](../source/SpaceTimeHeat.cpp) evaluates the following estimator, using zero for nonpositive CDF arguments.

$$
w_i=\frac{P_a(n_i)}{q_i(n_i)},\qquad
z_{ij}=\frac{\kappa(t-\theta_j)-S_i}{R^2},\qquad
\widehat u(x,t)=b+\frac{1}{D}\sum_i w_i\sum_j g_j(Y_i)F_{r,\mu_i}(z_{ij}).
$$

For a launch, $q_i=1$. For a reused exit taken from local entry $a_i$, $q_i=P_{a_i}$. All samples enter the default denominator $D=\sum_i w_i$, even those with no time left. This self-normalization preserves bounds on a step or pulse but may introduce finite-sample ratio bias. `Normalization::Count` uses the number of exits instead for comparisons. The starts-only field uses the launch subset and its own denominator. Set `Settings::reuse=false` to disable intermediate recording entirely. That changes subsequent walks, so it is a different experiment from the paired starts-only estimate.

A query inside the tolerance shell reads the projected boundary directly. At $t=0$ the specified initial value wins everywhere. At later times shell values include jumps at equality. An interior point still requires positive travel time after a switch.

## Computing the conditional law

For a boundary spherical harmonic of degree $\ell$, the steady radial extension is $r^\ell$. Subtract its evolution with zero Dirichlet boundary to obtain the response to a unit step. If $\alpha_{\ell k}$ are the positive zeros of the spherical Bessel function $j_\ell$, the expansion coefficient of $r^\ell$ is

$$
\frac{\int_0^1 s^{\ell+2}j_\ell(\alpha_{\ell k}s)\,ds}
{\int_0^1 s^2j_\ell(\alpha_{\ell k}s)^2\,ds}
=\frac{2}{\alpha_{\ell k}j_{\ell+1}(\alpha_{\ell k})}.
$$

The addition theorem and division by the Poisson density give, with $L_\ell$ the Legendre polynomial,

$$
F_{r,\mu}(z) = 1-\frac{1}{P_a(n)}
\sum_{\ell\ge0}(2\ell+1)L_\ell(\mu)
\sum_{k\ge1}\frac{2j_\ell(\alpha_{\ell k}r)}
{\alpha_{\ell k}j_{\ell+1}(\alpha_{\ell k})}
e^{-\alpha_{\ell k}^2z}.
$$

Differentiating the negative exponential term gives the density with a positive $\alpha_{\ell k}^2$ multiplier. At the center only degree zero survives, yielding $1-2\sum_{k\ge1}(-1)^{k+1}e^{-k^2\pi^2z}$. Using a center clock for an offset query would lose the angular dependence.

[HeatBall.cpp](../source/HeatBall.cpp) finds roots between consecutive zeros of the previous degree with safeguarded Newton steps. It uses upward recurrence in the oscillatory region and a normalized downward recurrence below it. The direct expansion keeps degrees through 56 and terms with $\alpha^2 z\le48$. It returns zero up to $z=0.001$ and one from $z=4$. The radial heat evolution in each degree lies between zero and $r^\ell$ by comparison with the stationary solution. Thus the omitted angular contribution to the CDF is bounded by $\sum_{\ell>56}(2\ell+1)r^\ell/P_a(n)$. This is only an angular truncation bound.

The first lookup builds a read-only table of 49 radii, 81 angular coordinates and 145 time knots $(k/96)^2$. Spatial coordinates concentrate samples at large offsets and near-facing exits. The four neighboring curves are blended with nonnegative bilinear weights. Endpoint slopes are limited to the interval from zero to three times the secant on both adjacent time intervals. Monotone cubic Hermite interpolation then supplies both the CDF and its derivative. At $z=2.25$ the remaining tail is already below the precision of the stored float CDF. The table uses 4,604,040 bytes on the tested build.

The [kernel tests](../tests/TestHeatBall.cpp) integrate over the Poisson density to recover the independently known radial survival law and compare conditional Laplace transforms with the [screened Poisson solver](../source/PDEKernel.h). On the tested build the largest absolute discrepancies were $2.69\times10^{-5}$ and $2.52\times10^{-5}$ respectively. A 600-point seeded comparison with the direct expansion found maximum absolute errors of $8.42\times10^{-5}$ in CDF and $0.0137$ in dimensionless density. These are sampled checks. They do not bound all interpolation, clock inversion or shell errors.

## Variance and derivatives

Fix a query, a time, the recorded exits, the importance weights and their suffixes. A sampled first clock contributes one indicator for a step. For a rectangular pulse it contributes the difference of two nested indicators using **the same clock**. In either case, for amplitude $g_i$, its success probability is $p_i=F(z_{i,\mathrm{on}})$ for a step or $p_i=F(z_{i,\mathrm{on}})-F(z_{i,\mathrm{off}})$ for a pulse. Replacing each indicator by $p_i$ is conditional averaging, also called Rao–Blackwellization.

If fresh first clocks are conditionally independent across exits for this query, the removed conditional variance is

$$
V_{\rm clock}=\sum_i (w_i g_i / D)^2 p_i(1-p_i).
$$

For any fixed reference value the conditional expected squared error with sampled clocks equals the squared error of the integrated estimate plus $V_{\rm clock}$. This identity holds for the same numerical CDF and the same cache. It isolates the clock effect from the effect of collecting more intermediate visits. [ClockVariance.cpp](../benchmarks/ClockVariance.cpp) rebuilds the seeded cache outside the timed region and verifies the conditional mean pointwise before reporting the average of this variance. Shared probes, frames and suffixes correlate observations. Use independent launch seeds to assess variability.

For one jump the factors multiplying $(w_i/D)g_j(Y_i)F'_{r,\mu_i}(z_{ij})$ are

| Quantity | Multiplier |
| --- | ---: |
| Time derivative | $\kappa/R^2$ |
| Onset derivative | $-\kappa/R^2$ |
| World diffusivity derivative | $(t-\theta_j)/R^2$ |

All three vanish before the jump reaches the point. To differentiate one switch in a longer schedule, evaluate that signed jump alone and negate the rate. Shifting the whole schedule gives the negative of the summed rate. Amplitude dependence is linear. The derivative at a discontinuous shell switch does not exist in the classical sense. The API reports the regular part, zero on the shell, excluding impulses. The terminal saves `du_dt` and `du_dkappa` with the latter scaled to the **normalized** diffusivity control.

[Space-time tests](../tests/TestSpaceTimeHeat.cpp) check common-path finite differences, temporal and spatial changes, exact initial and shell values, replay after destroying the original mesh, deterministic parallel reduction, the maximum principle, and convergence. They also compare the rate and diffusivity sensitivity to centered differences of the analytic cube solution at three interior points and four times. At 16,384 launches the largest absolute discrepancies were 0.0262 and 0.0179 respectively, rounded up. Density noise can grow near the boundary because of the factor $1/R^2$.

## Analytic cube reference

For $[-1,1]^3$, let $S(x,z)$ and $M(x,z)$ be the one-dimensional heat evolutions of $1$ and $x$ with absorbing endpoints. The killed three-dimensional heat semigroup separates. For a uniform boundary change, the response is $1-S_x S_y S_z$. For the ramp $(1+x_3)/2$, it is

$$
\frac{1+x_3-S_x S_y (S_z+M_z)}{2}.
$$

Here the subscripts denote axes, and the clock is $\kappa(t-\theta)$ in each factor. The response is zero for a nonpositive interior budget. [HeatPulse.cpp](../source/HeatPulse.cpp) evaluates a reflected-image expansion at short times and the sine and cosine series at longer times. Subtract two step responses for a finite pulse. No mesh distance, probe setting or random seed enters this calculation.

## Measurements

Build the optional benchmark in Release. For example, from the repository root on macOS or Linux run

```sh
cmake -S . -B build/paper-a -DCMAKE_BUILD_TYPE=Release -DBUILD_PDE_BENCHMARKS=ON -DBUILD_PDE_PREVIEW=OFF
cmake --build build/paper-a --parallel
(cd build/paper-a && ctest --output-on-failure)
./build/paper-a/HeatBenchmark cube pulse 48 64 61 5 6
```

The positional arguments select mesh (`cube` or `spot`), forcing (`step` or `pulse`), image size, launches, frames, independent seeds and workers. The benchmark writes CSV to standard output and setup information to standard error. To repeat the table, use both forcings at 64 launches for both meshes, then at 24 for the cube and 32 for Spot.

All runs below used macOS arm64, AppleClang 21, six workers, a midpoint slice, 61 evenly spaced frames through $t=0.4$, normalized diffusivity 0.5 and mesh tolerance 0.0005. The step is uniform from time zero. The pulse uses the Z ramp from 0.02 to 0.14. Both baseline methods share walks across frames and skip interior-position sampling for a known uniform initial value. WoS uses launches per interior point. Both probe methods use launches per probe.

The errors pool squared differences across seeds 1–5, all queries and the 60 positive-time frames, then take one square root. The cube has 2,116 queries with analytic reference values. Spot has 834 queries and uses an independent 2,048-walk WoS reference per interior point. The estimated RMS noise in that reference is 0.00479 for the step and 0.00375 for the pulse, from two independent half-budget estimates. Spot differences include reference noise and share its mesh tolerance.

Each entry below gives **median seconds / pooled RMSE** at 64 launches. ST-WoP time includes tracing and evaluation with the shared table ready. The replay column isolates evaluation on an existing cache. The final column gives the error using only launch exits of that same cache.

| Mesh and heating | WoS | Sampled WoP | ST-WoP | Replay seconds | Starts-only RMSE |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cube step | 0.354 / 0.04731 | 0.927 / 0.04249 | 0.236 / 0.02764 | 0.127 | 0.04870 |
| Cube pulse | 0.333 / 0.02784 | 0.920 / 0.02422 | 0.276 / 0.01597 | 0.159 | 0.02593 |
| Spot step | 0.583 / 0.02760 | 0.421 / 0.02583 | 0.148 / 0.01879 | 0.034 | 0.02687 |
| Spot pulse | 0.790 / 0.02143 | 0.470 / 0.02028 | 0.198 / 0.01446 | 0.067 | 0.02100 |

One-time kernel setup took 0.039–0.131 s across the eight processes. For example, adding the cube pulse process's 0.050 s setup to its 0.276 s median leaves little timing advantage over WoS for a single solve at 64 launches. At this budget ST-WoP traced 26,112 paths for the cube and 13,760 for Spot. Median cache payloads were 3.47 MB and 1.62 MB respectively. The per-seed [CSV](space-time-heat.csv) includes both starting and reused errors, step counts, timings and the conditional clock variance. The two rightmost columns repeat each process's setup time and reference noise from the benchmark log.

The following comparison uses **different launch counts** to approach the WoS error at 64 walks. The selected ST-WoP budgets yielded slightly lower pooled errors. These are discrete measurements, without interpolation to a claimed exact error match.

| Case | ST-WoP launches per probe | ST-WoP RMSE | ST-WoP median seconds | WoS median seconds at 64 |
| --- | ---: | ---: | ---: | ---: |
| Cube step | 24 | 0.04606 | 0.092 | 0.354 |
| Cube pulse | 24 | 0.02562 | 0.112 | 0.333 |
| Spot step | 32 | 0.02552 | 0.110 | 0.583 |
| Spot pulse | 32 | 0.01941 | 0.105 | 0.790 |

At 64 launches, integrating the query clock removed an estimated 13.2% of conditional expected squared error for the cube step, 20.6% for the cube pulse, 17.3% for the Spot step and 18.1% for the Spot pulse. The fraction is `mean(clock_variance) / (mean(rmse²) + mean(clock_variance))`. It compares to sampling the first clock on the **same** graph. The separate sampled WoP baseline uses a Doob connection, fewer intermediate visits and a time horizon.

Method order rotates across seeds. Timings exclude mesh loading, slice generation, reference computation, the variance audit, derivatives, file output and display. The clock cost varied between runs, and five seeds on one machine provide limited evidence. More frames increase evaluation work, more boundary jumps require additional passes, and a new mesh or sampling budget needs a fresh trace. The table and shell approximation can leave residual bias as walk counts grow.

## Scope of the research comparison

The fixed probes build on [Huang et al., Probe-based Walk on Spheres for Efficient Path Reusing](https://t7imal.github.io/projects/2026wop/). Related work already studies shared walks across space and time, including [Liao and Li, Constellations of Clusters](https://arxiv.org/abs/2612.21450). This implementation tests conditional clock integration, a replayable geometry cache and response sensitivities. The measurements compare the three local CPU methods. Claims of priority and comparisons with other published implementations are outside this experiment. [Case 7](GaussianHeat.md) tests nonuniform initial fields separately.
