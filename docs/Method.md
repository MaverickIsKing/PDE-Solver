# Monte Carlo methods for 3D Dirichlet problems

Consider a bounded three-dimensional domain with a closed triangular boundary. Fix the sign convention $-\Delta u=f$ and $u=g$ on the boundary. Here $f$ is a scalar constant. We want $u(x)$ for an arbitrary set of interior points. A slice is just a convenient way to choose many of them.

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

## How the mesh bounds a walk

The [boundary hierarchy](../source/BVH.cpp) answers two different questions. First, `Contains` counts crossings along a ray to decide which side of the boundary contains a query. An odd count places the point inside. At shared triangle edges the crossing rule counts a single intersection.

During a walk, `ClosestPoint` computes the shortest distance to the surface in any direction. This distance determines the largest safe sphere around the current point. A single ray can miss a closer face and produce a sphere that crosses the boundary. The nearest-point search skips a bounding box only when its distance bound rules out a closer triangle.

The renderer calls `BVH::RayIntersect` on the full scene and keeps the nearest visible primitive. For a PDE solve, `PDESolver` builds a tree over one closed [SceneObject](../source/SceneObject.cpp) using the same `BVH::BuildNode` routine. Both paths use the world-space vertices already stored by [Triangle](../source/Triangle.cpp). The solver converts those float coordinates to double precision for projections, crossings and walk accumulation.

The [cube tests](../tests/TestSolver.cpp) compare a ray hit with a closest-point projection after translation and scaling. The [scene test](../tests/TestScene.cpp) also exercises rotation by passing the Spot object from the Cornell box directly to the solver.

### From the equations to the code

[PDESampler::SampleExit](../source/PDESampler.h) draws an exit direction from the Poisson kernel. In [PDESolver.cpp](../source/PDESolver.cpp), `TraceWalk` records the accumulated source at each exit, `Solve` subtracts that prefix from the final payoff, and `Reconstruct` blends the nearby probe estimates. The ordinary sphere walk uses the same `TraceWalk` with no probe grid.

## A first research experiment

Use the CPU API with the harmonic cubic $h(x,y,z)=x^3-3xy^2$. Because $\Delta h=6x-6x=0$, the exact reference is available on any domain. Run several independent seeds at fixed probe placement and increasing path counts. Estimate both bias and variance across runs. For a query away from the probe center this exercises the first missing harmonic order. Extend the moments to order three or use a separate batch to estimate a residual. Assess whether the reduction in squared bias justifies additional storage and evaluation time. Compare to ordinary WoS at equal elapsed time.

Next try a proposal $q=(1-\alpha)P_a+\alpha q_{\rm guide}$ with $0\le\alpha<1$. A truly guided continuation needs the factor $P_a/q$ in the path throughput and a matching update to the reuse weights. Start with held-out training paths and validate the constant and linear moments before measuring variance. Existing work on [guiding for Walk on Stars](https://arxiv.org/abs/2410.18944) is a useful point of comparison.

## Related reading

- [Sawhney and Crane, Monte Carlo Geometry Processing (2020)](https://www.cs.cmu.edu/~kmcrane/Projects/MonteCarloGeometryProcessing/) develops closest-point Monte Carlo solvers on volumetric domains.
- [Huang, Fang, Zhang, Liu and Fu, Stochastic Normal Orientation for Point Clouds (2024)](https://ustc-gcl-f.github.io/projects/SNO/SNO.html) relates local orientation to a statistical inside/outside model. The present code assumes a closed surface with consistent position indices.
- [Zhao, Fang and Liu, Surface Multigrid via Global Parametric Domain Simplification (2026)](https://doi.org/10.1111/cgf.70491) constructs interlevel transfer in a common parameter domain. This concerns a surface operator. The walks here solve in a volume, so use a volumetric reference for a direct numerical comparison.
- [Huang, Zhu, Fang and Liu, Probe-based Walk on Spheres for Efficient Path Reusing (2026)](https://t7imal.github.io/projects/2026wop/) is the main inspiration for the fixed probes and intermediate-state reuse.

## Geometry and mesh credits

The path tracer, example scenes and shared BVH come from [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer), which credits the [FortuneRenderer course implementation](https://github.com/woyaofacai/FortuneRenderer). Both programs use the meshes in [scenes/mesh](../scenes/mesh).
