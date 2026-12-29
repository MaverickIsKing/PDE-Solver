# Steady and time-dependent PDEs on triangle meshes

Consider a bounded three-dimensional domain with a closed triangular boundary and prescribed boundary values $u=g$. We start with $-\Delta u=f$ for a scalar constant $f$. The [additional equations](#additional-equations) extend these walks to absorption, drift and direction-dependent diffusion. The [heat equation](#time-dependent-heat-equation) adds a random travel time to each sphere jump in the same domain. All cases display a YZ slice through the volume.

## Walk on Spheres

For a ball $B(c,R)$ inside the domain write $x=c+Ra$, $\lVert a\rVert<1$. Let $\sigma$ be uniform **probability** measure on the unit sphere. With this normalization,

$$
P_a(n)=\frac{1-\lVert a\rVert^2}{\lVert n-a\rVert^3},
\qquad \int P_a(n)\,d\sigma(n)=1.
$$

Define $v(x)=f(R^2-\lVert x-c\rVert^2)/6$. Since $\Delta\lVert x-c\rVert^2=6$, we have $-\Delta v=f$, and $v$ vanishes on the sphere. The function $u-v$ is harmonic in the ball, so its Poisson integral gives

$$
u(x)=v(x)+\int_{S^2}P_a(n)u(c+Rn)\,d\sigma(n).
$$

At the center, $P_0=1$. Choose $c=x$, $R=\operatorname{dist}(x,\partial\Omega)$ and jump to a uniform point on that sphere. Repeat until the distance falls below $\varepsilon$. The returned sample is

$$
g(\pi(X_m))+\sum_{j<m}\frac{f R_j^2}{6},
$$

where $\pi$ denotes a nearest point on the physical boundary. For a unit ball, $g=0$ and $f=6$, the exact solution is $1-\lVert x\rVert^2$. A walk from the center collects $1$ and reaches the boundary immediately. This test fixes both the sign and the factor of six.

The PDE identity is exact. Replacing the final thin shell by a boundary projection introduces numerical bias. For pure Laplace, harmonicity makes $u(X_j)$ a martingale. With a source, add the accumulated local contributions to get the martingale.

## Walk on Probes

A single random walk carries a valid continuation at every stopping point. For an intermediate exit $Y$ the remaining payoff estimates $u(Y)$ by the Markov property. Under a nonzero source, subtract every contribution already collected **through the exit**. Otherwise the earlier heat contributions would leak into the estimate at $Y$.

The useful geometric choice in [Huang, Zhu, Fang and Liu (2026)](https://t7imal.github.io/projects/2026wop/) is to arrange for many exits to land on the same finite family of spheres. Each such sphere now has a well-defined integration domain. For a visit starting at local coordinate $a$ the exit direction has density $P_a$. For a different local query $s$,

$$
\mathbb E_{N\sim P_a\,d\sigma}
\left[\frac{P_s(N)}{P_a(N)}\,H\right]
=\int_{S^2} P_s(n)\,u(c+Rn)\,d\sigma(n),
$$

where $H$ is an exact continuation in the idealized identity. The ratio converts one sampling law into another. A control variate may subtract a constant inside the integral and add it back outside, since the kernel has unit mass. The identity concerns one visit with its starting point given. Reusing many correlated visits, normalizing random weights, estimating the control from the same samples and truncating the expansion require separate error analysis.

### The actual estimator in this project

1. Sort queries by distance from the physical boundary, largest first. If the next point is outside the inner 60% of every existing probe, create a probe of radius $0.99$ times the distance. A projected YZ grid narrows the candidates before a 3D test.
2. Launch uniform samples from each probe surface. Entering the inner region of another probe triggers an off-center Poisson jump. Else take a centered WoS step. Cache each probe exit, its inverse density and accumulated source. The initial launch has weight 1 and zero prefix.
3. After termination, convert each exit to a suffix payoff. For local query $s$ replace the kernel by its order-two Legendre expansion

$$
K_2(s,n)=1+3s\cdot n+\frac52\left[3(s\cdot n)^2-\lVert s\rVert^2\right].
$$

For weights $w_i=1/P_{a_i}(n_i)$, suffixes $H_i$ and $\bar H=\sum_i w_iH_i/\sum_i w_i$, the local approximation is

$$
\widehat u(c+Rs)=
\frac{fR^2}{6}(1-\lVert s\rVert^2)+\bar H+
\frac{\sum_i w_i(H_i-\bar H)[K_2(s,n_i)-1]}{\sum_i w_i}.
$$

Only moments against $1$, $n$ and $nn^\top$ are needed. The cache size per probe stays fixed when the walk count increases. For constant boundary data and zero source, all higher terms vanish sample by sample. A final smooth blend combines normalized estimates for probes with $\lVert s\rVert<0.9$.

The manufactured harmonic and Poisson solutions are quadratic, so after the exact local particular solution is removed they have no neglected high-order modes. Real boundary data can contain higher frequencies. Even an unlimited sample budget will not remove degree-two truncation error for general data. Compare to ordinary WoS and vary both $\varepsilon$ and the approximation order.

## Additional equations

The CPU solver handles the steady equation

$$
-\nabla\cdot(D\nabla u)+b\cdot\nabla u+\lambda u=f.
$$

The diffusion matrix $D$ is positive diagonal and $\lambda\ge 0$. All coefficients are constant. The implementation requires $f=0$ when $b\ne 0$. The examples in the menu use normalized coordinates $(X,Y,Z)=(x-c)/L$, where $c$ is the bounding box center and $L$ its longest half-extent. The following equations use derivatives in these normalized coordinates.

| Example | Equation | Exact field |
| --- | --- | --- |
| Screened Poisson | $-\Delta u+A u=0.2 A$ | $0.2+0.4(\exp(\sqrt A(Z-1))+\exp(-\sqrt A(Y+1)))$ |
| Advection–diffusion | $-\Delta u+B u_Z=0$ | $0.5+0.25Z+0.125 B Y^2$ |
| Anisotropic diffusion | $u_{XX}+d u_{YY}+u_{ZZ}=0$ | $0.45+0.25Z+0.45(Y^2-d Z^2)/\max(d,1)$ |

The CLI converts $A$ to $\lambda=A/L^2$ and $B$ to $b_z=B/L$ in world coordinates. For the last example $D=\mathrm{diag}(1,d,1)$. The walks evaluate these functions on the boundary. Only after the solve does the comparison evaluate them at the interior queries.

### Ellipsoids and transport

Set $M=\max_i D_{ii}$ and $S_{ii}=\sqrt{D_{ii}/M}$. Under $x=c+S y$, the diffusion operator becomes $-M\Delta_y$. A sphere of radius $R$ in $y$ maps to an ellipsoid with semiaxes $R S_{ii}$ in world coordinates. Since every axis is at most $R$, the original BVH distance remains safe. Strong anisotropy can make walks longer.

With $h=D^{-1}b/2$, substitute $u(x)=\exp(h\cdot(x-c))v(y)$. The first derivatives cancel. The transformed equation is $-\Delta_y v+k^2v=f/M$ with

$$
k^2=(\lambda+b\cdot h/2)/M.
$$

The right side stays constant because drift and forcing cannot both be nonzero here. Each step from $x$ to $x'$ includes the factor $\exp(h\cdot(x-x'))$. Each probe stores moments of the transformed boundary values relative to its own center and transforms back at the query.

### Screened exits

For $z=kR$ a centered exit retains $z/\sinh(z)$. [Sawhney and Crane, Monte Carlo Geometry Processing, Appendix](https://www.cs.jhu.edu/~misha/ReadingSeminar/Papers/Sawhney20.pdf#page=18)

At relative radius $r$ the regular degree-$l$ solution gains a factor $F_l(zr)/F_l(z)$ over its harmonic value $r^l$. Removing the leading power and normalizing the modified spherical Bessel function at zero gives the following series. [NIST DLMF, Eq. 10.53.3](https://dlmf.nist.gov/10.53#E3)

$$
F_l(z)=1+\sum_{j=1}^{\infty}\prod_{m=1}^{j}\frac{z^2}{2m(2l+2m+1)}.
$$

For an off-center step, the sampler still draws from $P_a$. The walk multiplies its weight by the screened density divided by $P_a$. To compute that ratio, [PDEKernel.h](../source/PDEKernel.h) sums the change to the Legendre expansion through degree 56. Walks enter only the inner 60 percent of a probe, and placement caps $kR$ at 2. The probe cache still reconstructs only degrees 0 through 2, each with its own radial factor. Fine details can therefore differ from the exact solution even with many walks.

For nonzero screening the prefix stores the log of the product of step weights. Subtract the log prefix at an earlier exit before exponentiating to get its remaining weight $W$. The suffix payoff is $Wg+(1-W)(f/M)/k^2$. The local source contribution in a probe uses the degree-zero loss $1-F_0(zr)/F_0(z)$ in place of $1-W$. When $k=0$ the solver uses the original additive Poisson formula.

### Comparing to the exact solution

For each interior sample, let $e_i=\widehat u_i-u_i$. The MiniFB title reports the current RMSE $\sqrt{\sum_i e_i^2/N}$. The terminal also reports the final mean absolute error $\sum_i |e_i|/N$ and maximum absolute error $\max_i |e_i|$. The estimate and reference share a blue–teal–yellow scale. The error image maps zero to dark blue, half the maximum to red and the largest absolute error to gold. Heat playback keeps these ranges fixed across all frames. Black pixels outside the domain are excluded from every metric.

## Time-dependent heat equation

[SolveHeat](../source/HeatSolver.cpp) solves $\partial_t u=\kappa\Delta u$ with an initial temperature and time-dependent Dirichlet boundary values. The longest half-extent of the mesh is $L$. If the user enters diffusivity $D$, the program sets $\kappa=DL^2$ in world coordinates.

The [heat example](../source/HeatGaussian.cpp) places a Gaussian at the interior slice sample $p_0$ farthest from the mesh. It starts with width $\sigma_0=0.15L$ and variance $v(t)=\sigma_0^2+2\kappa t$. The three-dimensional heat kernel gives the following reference field for a Gaussian of initial peak one. [University of New Mexico heat equation notes](https://math.unm.edu/~lorenz/463/h.pdf#page=69)

$$
u(p,t)=\left(\frac{\sigma_0^2}{v(t)}\right)^{3/2}
\exp\left(-\frac{\lVert p-p_0\rVert^2}{2v(t)}\right).
$$

### A sphere walk with a clock

The estimator follows the time-exhaustion approach of Zhou, Sawhney, d'Eon and Jarosz. A centered sphere has a uniform exit direction independent of the exit time. For a spatially varying initial field, a walk that runs out of time inside a sphere must sample the particle position conditional on survival in that sphere. [Grid-Free Monte Carlo for Time-Dependent Diffusion, Sections 4.1–4.2](https://borowiecki.dev/pdf/2609.12306#page=7)

For a query at time $T$, begin with elapsed time $s=0$. Each step of `TraceHeatWalk` uses the same triangle BVH and uniform directions as steady WoS.

1. Find the closest surface point and its distance $R$. If $R\leq\varepsilon$, return the prescribed boundary value at that point and time $T-s$.
2. Sample a uniform direction $\omega$ and a dimensionless first exit time $\tau$. The elapsed time for this sphere is $\eta=R^2\tau/\kappa$.
3. If $s+\eta\leq T$, move from $x$ to $x+R\omega$, add $\eta$ to $s$ and repeat.
4. Otherwise, sample a radius $\rho$ inside the unit ball conditional on survival for $a=\kappa(T-s)/R^2$. Average the initial values at $x+R\rho\omega$ and $x-R\rho\omega$. Both directions have the correct distribution, and the pair cancels the linear part of the initial field.

At $T=0$ the solver evaluates the initial condition directly. At positive times each pixel averages the requested number of paths. The Gaussian reference supplies the initial and boundary data. The solver can use other callbacks without an interior reference.

### Sampling time and position

The unit ball survival probability is $Q(a)=2\sum_{n=1}^\infty(-1)^{n+1}\exp(-n^2\pi^2a)$. The formulas below use the centered heat kernel and its outward flux. [Zhou et al., equations 6–9 and 27](https://borowiecki.dev/pdf/2609.12306#page=6)

For the exit clock, `SampleHeatExitTime` proposes $\tau=-\log(x)/\pi^2$ with $x$ uniform in $(0,1)$. Dividing $-Q'(\tau)$ by twice the proposal density gives the acceptance probability

$$
A(x)=\sum_{n=1}^{\infty}(-1)^{n+1} n^2 x^{n^2-1}.
$$

The factor of two bounds the density because the exit time is a sum of exponential variables with rates $n^2\pi^2$. Conditioning on the sum of terms after the first bounds the density ratio by $\prod_{n=2}^{\infty} n^2/(n^2-1)=2$. [Exit-time factorization, equations 21–22](https://borowiecki.dev/pdf/2609.12306#page=8) The code decides acceptance as soon as successive alternating bounds allow it. It discards $x>0.95$ to avoid cancellation in the extreme short-time tail, which carries less than $3\times 10^{-20}$ probability.

The conditional radius density used by `SampleHeatRadius` is

$$
p(\rho\mid a)=\frac{2\pi\rho}{Q(a)}
\sum_{n=1}^{\infty} n\sin(n\pi\rho)\exp(-n^2\pi^2 a),\qquad 0<\rho<1.
$$

For $a<0.1$, the proposal is the length of a 3D Gaussian with component variance $2a$. The solver rejects radii outside the sphere and corrects for the absorbing surface using reflected images at $\pm 2$ and $\pm 4$. For $a\geq 0.1$, it proposes density $2\rho$ and evaluates six sine terms. After dividing out the first exponential, the sum is bounded above by $\sum_{n\geq 1} n\exp(-(n^2-1)\pi^2/10)<1.11$.

### Reusing paths across display times

WoS and sampled WoP trace one set of paths up to the requested horizon. ST-WoP traces shared paths to the surface so that the end time can change later. While a path is inside one sphere, every display time before that sphere's exit can use its own conditional initial sample. Once the path reaches the surface, each later frame uses the same projection with its own boundary time. A separate random stream replays the same variates for the interior samples. This keeps the sphere sequence independent of the number of frames and correlates adjacent estimates to reduce flicker.

The frames estimate temperatures at fixed times. The shared samples do not represent the trajectory of a single particle. More paths reduce sampling noise. The boundary tolerance controls projection bias.

### Walk on Probes for heat

Two points can share a path after it leaves a probe and still take different amounts of time to get there. For example, if a point takes 0.03 time units to reach the exit, the frame at 0.02 uses the initial temperature inside the probe. The frame at 0.10 has 0.07 time units left to explore the shared path.

[HeatProbes.cpp](../source/HeatProbes.cpp) adapts the [fixed-probe reuse idea](https://t7imal.github.io/projects/2026wop/) to the heat equation. The steady and transient solvers share [probe placement](../source/PDEProbes.h). Heat assigns each interior query to the covering probe with the smallest normalized distance to its center. Each probe launches uniform surface samples. The solver stores jumps and their durations in batches so that different queries can read the same continuation at different times.

**Connecting a query to an exit.** In unit probe coordinates, let $a$ be the current position and $n$ the shared exit. A Doob $h$-transform with the Poisson kernel $h(a)=(1-\lVert a\rVert^2)/\lVert n-a\rVert^3$ conditions the walk on leaving at $n$. [Lawler, Chapter 8, p. 250](https://www.math.uchicago.edu/~lawler/finbook.pdf#page=256)

For an inner sphere of radius $r$, this gives the direction $v$ density $h(a+rv)/h(a)$ relative to uniform directions. The implementation proposes a direction using `SampleExit` with argument $r(n-a)/\lVert n-a\rVert^2$. Its density supplies the inverse cube in the kernel. The remaining acceptance probability is

$$
\frac{1-\lVert a+rv\rVert^2}{1-(\lVert a\rVert-r)^2}.
$$

The average of $h$ on every centered sub-sphere equals $h(a)$. The centered exit-time law therefore still applies. If the time budget expires inside a jump, the solver samples the conditional radius as in WoS and applies the direction rule at that smaller radius. At the exact probe center, symmetry allows a direct jump with the centered clock.

**Reusing another probe's exit.** A launch can also contribute one intermediate exit, from the first other probe it enters. The walk samples that exit using the Poisson density at the entry point, connects to it and traces a full time budget from the new exit. A query reusing the path skips all jumps preceding that exit. This avoids charging the original walk's travel time to a different query.

For a query at $s$, the contribution from exit $n$ has weight $P_s(n)$ for a uniform launch or $P_s(n)/P_a(n)$ for an intermediate exit sampled from $a$. The solver divides the weighted sum by the total weight. The CSV column `starts_only` uses uniform launches alone. Both estimates preserve a constant temperature. Self-normalization can introduce finite-sample bias, and shared samples correlate the estimates. Local connections project to the target when the remaining distance in unit coordinates falls below $\varepsilon/R$ clamped to $[10^{-9},10^{-3}]$.

[Heat tests](../tests/TestHeat.cpp) check the exit-time distribution, conditional radii and directions, diffusion along X, time-dependent boundaries, constant temperatures, worker-count reproducibility and convergence on a Gaussian for all three methods.

### Nonuniform initial temperatures with space-time Walk on Probes

Problem 7 offers ST-WoP as method 3. A path can still be inside the first probe at the observation time. In that case the solver samples the initial temperature from the absorbing heat kernel. For paths leaving the probe, it integrates the probability of reaching a shared exit within a sampled time interval. It then locates the sphere where the time runs out or reads the boundary at the remaining time. [The field guide](GaussianHeat.md) gives the estimator, API and measured comparison with WoS and sampled WoP.

### Boundary heating with space-time Walk on Probes

Problem 8 uses a uniform initial temperature and piecewise constant boundary data. Integrating the conditional time to a shared exit replaces a fresh query-to-exit walk. The remaining delay and boundary point can answer new schedules without another mesh traversal. See [the derivation, API and numerical comparisons](SpaceTimeHeat.md).

## How the mesh bounds a walk

The [boundary hierarchy](../source/BVH.cpp) answers two different questions. First, `Contains` counts crossings along a ray to decide which side of the boundary contains a query. An odd count places the point inside. At shared triangle edges the crossing rule counts a single intersection.

During a walk, `ClosestPoint` computes the shortest distance to the surface in any direction. This distance determines the largest safe sphere around the current point. A single ray can miss a closer face and produce a sphere that crosses the boundary. The nearest-point search skips a bounding box only when its distance bound rules out a closer triangle.

For ray queries, [Scene](../source/Scene.cpp) calls `BVH::RayIntersect` to find the nearest hit. For a PDE solve, `PDESolver` builds a tree over one closed [SceneObject](../source/SceneObject.cpp) using the same `BVH::BuildNode` routine. Both paths use the world-space vertices already stored by [Triangle](../source/Triangle.cpp). The solver converts those float coordinates to double precision for projections, crossings and walk accumulation.

The [cube tests](../tests/TestSolver.cpp) compare a ray hit with a closest-point projection after translation and scaling. The [scene test](../tests/TestScene.cpp) checks both direct and BVH-accelerated hits and solves a constant field on the same transformed cube.

### From the equations to the code

[PDESampler::SampleExit](../source/PDESampler.h) draws an exit direction from the Poisson kernel. In [PDESolver.cpp](../source/PDESolver.cpp), `TraceWalk` records the accumulated source at each exit, `Solve` subtracts that prefix from the final payoff, and `Reconstruct` blends the nearby probe estimates. The ordinary sphere walk uses the same `TraceWalk` with no probe grid.

### CPU threads

[PDEThreads::Run](../source/PDEThreads.h) follows the loop in MaverickRenderer’s `RunRenderThread`. Each thread calls `fetch_add(1)` on a shared index until no work remains. In WoS the index identifies a query, just as it identifies a pixel in the renderer. One thread traces all walks for that query and writes its result. The threads share a read-only BVH and join before the next phase.

WoP paths can contribute to several probes. Workers trace a batch of paths into separate slots. The steady solver adds their contributions to the probe moments in launch order, then distributes the reconstruction across queries. The heat solver groups the paths by probe and lets each query accumulate its own temperatures. Assigning seeds before dispatch and combining contributions in a fixed order makes the result independent of thread scheduling.

## A first research experiment

Use the CPU API with the harmonic cubic $h(x,y,z)=x^3-3xy^2$. Because $\Delta h=6x-6x=0$, the exact reference is available on any domain. Run several independent seeds at fixed probe placement and increasing path counts. Estimate both bias and variance across runs. For a query away from the probe center this exercises the first missing harmonic order. Extend the moments to order three or use a separate batch to estimate a residual. Assess whether the reduction in squared bias justifies additional storage and evaluation time. Compare to ordinary WoS at equal elapsed time.

Next try a proposal $q=(1-\alpha)P_a+\alpha q_{\rm guide}$ with $0\le\alpha<1$. A truly guided continuation needs the factor $P_a/q$ in the path throughput and a matching update to the reuse weights. Start with held-out training paths and validate the constant and linear moments before measuring variance. Existing work on [guiding for Walk on Stars](https://arxiv.org/abs/2410.18944) is a useful point of comparison.

## Related reading

- [Sawhney and Crane, Monte Carlo Geometry Processing (2020)](https://www.cs.cmu.edu/~kmcrane/Projects/MonteCarloGeometryProcessing/) develops closest-point Monte Carlo solvers on volumetric domains.
- [Huang, Fang, Zhang, Liu and Fu, Stochastic Normal Orientation for Point Clouds (2024)](https://ustc-gcl-f.github.io/projects/SNO/SNO.html) relates local orientation to a statistical inside/outside model. The present code assumes a closed surface with consistent position indices.
- [Zhao, Fang and Liu, Surface Multigrid via Global Parametric Domain Simplification (2026)](https://doi.org/10.1111/cgf.70491) constructs interlevel transfer in a common parameter domain. This concerns a surface operator. The walks here solve in a volume, so use a volumetric reference for a direct numerical comparison.
- [Huang, Zhu, Fang and Liu, Probe-based Walk on Spheres for Efficient Path Reusing (2026)](https://t7imal.github.io/projects/2026wop/) is the main inspiration for the fixed probes and intermediate-state reuse.

## Geometry and mesh credits

The scene objects, ray queries, BVH and [meshes](../scenes/mesh) come from [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer), which credits the [FortuneRenderer course implementation](https://github.com/woyaofacai/FortuneRenderer).
