# Gaussian splatting with Walk on Probes

For [local color editing](WalkOnProbes.md), choose the plane, the studio part or an existing PLY and press **Enter** at the problem prompt. The editor solves only the selected splats and saves the current view and model on request.

For the numbered experiments, run `PDESolver` with no arguments. Select **4** for the studio photos, **5** for the original plane, **1** for Spot or **3** for Blub. Paste a trained 3DGS PLY path at the same prompt to use an existing reconstruction. Choose a case below and press **Enter** through the remaining settings for a first run.

| Case | Domain | Comparison in MiniFB |
| --- | --- | --- |
| **8 · Graph heat** | Heat moves between connected splats. | Graph WoP, implicit Euler, absolute difference |
| **9 · Variable coefficients** | Spherical WoP or WoS in a continuous box enclosing the model. | Estimated field, analytic field, absolute error |
| **10 · Color restoration** | Edge-aware screened diffusion on the splat graph. | Noisy input, restored RGB, clean reference. With zero added noise the panels show the input, result and amount of change. |
| **11 · [View comparison](Comparison.md)** | Load fitted Gaussians and solve a visibility-weighted screened PDE. | Original rendering, WoP and a separate reference view. Press **4** for PCG. |

Cases 8 and 9 visualize a scalar PDE by changing the base color of the splats. Cases 10 and 11 solve for red, green and blue. All four run on the CPU. Case 11 loads the [bundled fitted models](../scenes/models.zip) directly. A positive sample count refits the colors on known geometry using the original camera poses and training views. Both workflows run offline.

## Rendering and controls

[Camera](../source/Camera.cpp) uses the left-handed view, perspective matrix and viewport convention from [MaverickRenderer](https://github.com/MaverickIsKing/MaverickRenderer/blob/0a4502d3d2e8b7f35df8922b515914c78555fd67/source/Camera.cpp). The projection Jacobian $J$ maps each rotated covariance to an ellipse, $J\Sigma J^T+0.3I$. The [renderer](../source/GaussianRenderer.cpp) sorts centers by depth and composites ellipses front to back in 16 by 16 tiles. It caches the visible contributions across fields and frames. Dense tiles can recompute their contributions to limit cache growth. Depth ordering by center is approximate for intersecting splats. See [3D Gaussian Splatting](https://repo-sam.inria.fr/fungraph/3d-gaussian-splatting/) and the [reference rasterizer](https://github.com/graphdeco-inria/diff-gaussian-rasterization/blob/main/cuda_rasterizer/forward.cu).

For OBJ files in cases 8–10, [GaussianScene](../source/GaussianScene.cpp) chooses triangles proportional to area, samples barycentric coordinates and rejects crowded neighbors. It aligns the short covariance axis to the interpolated normal. The program reads UV colors through the scene object's [material](../source/Material.cpp). It bakes sky, ground and soft directional lighting into the base color using [BVH visibility rays](../source/Light.cpp). These models retain the shapes of the original meshes. They have synthetic lighting and textures.

For a trained model, existing view-dependent color coefficients remain in the renderer. If a new base color is $c$, its constant real spherical harmonic coefficient is $(c-0.5)/0.28209479$. Only the DC color of an active splat changes. Color maps use a small amount of original luminance for shape cues. Error views suppress higher harmonics. Reported field errors use the uncolored scalar samples.

| Control | Effect |
| --- | --- |
| Click a panel heading or press **1**, **2**, **3** | Focus on a field. Press **0** or click Compare for all three. |
| **4** | Original appearance in cases 8 and 9. RGB error for case 10 with added noise. PCG for case 11. |
| Drag over a model or use **A/D**, **W/S** | Orbit the same camera in all panels in cases 8–10. |
| Scroll or use **+ / −** | Zoom. The range is 0.1 to 3. |
| **U** | Cycle the up axis. Try **−Y** on an upside-down capture. |
| **C** | Restore the initial camera. |
| Space, Left / Right, **R**, timeline | Pause, step, replay or scrub graph heat. Case 11 starts paused and steps through six fixed cameras. |
| **Esc** | Return to setup. |

Interactive saving defaults to **No**. In cases 8–10 answer **Y** to save a view at the initial camera pose. The BMP shows the final estimate or restored image. The CSV contains active-splat centers, raw estimates and references where available. The PLY contains the recolored model. Input geometry, rotations, scales, opacity and higher-order color terms stay fixed during the PDE solve. Changing the camera in the window does not rerun the PDE or change an export. In case 11 the export includes all six comparisons and scores, plus the WoP PLY.

## Graph heat

![WoP graph heat on Spot, the independent implicit solution and the absolute error](graph-heat.gif)

### Operator

The graph and the deterministic baseline follow [Yue, Ye and Li, GaussPDE, section 2](https://arxiv.org/html/2609.27264v1#S2). The stochastic block estimator below is an adaptation of [Huang et al., Probe-based Walk on Spheres for Efficient Path Reusing](https://t7imal.github.io/projects/2026wop/). The GaussPDE paper uses an implicit time step. Its reconstruction and camera regularization stages are outside this project.

[GaussianGraph.cpp](../source/GaussianGraph.cpp) keeps splats with opacity $a_i\ge0.02$. A k-d tree retrieves up to 50 nearby centers. For each node it keeps up to 10 neighbors using

$$
d_{ij}^2=(\mu_i-\mu_j)^T(\Sigma_i+\Sigma_j+\epsilon I)^{-1}(\mu_i-\mu_j).
$$

The directed weight combines overlap, opacity, base color, an optional boundary score $b_i$ and a material coefficient $k_i$.

$$
w_{ij}=\frac{2}{1/k_i+1/k_j}\sqrt{a_i a_j}
\exp\left(-d_{ij}^2/2-2\|c_i-c_j\|^2-\max(b_i,b_j)\right).
$$

The harmonic mean of the two material coefficients extends the paper's construction. Both values default to 1. Boundary scores default to 0. The implementation averages opposite directions, prunes weights below $10^{-8}$ and sets $L=D-W$. Heat masses $m_i$ are proportional to $(a_i+10^{-8})s_{ix}s_{iy}s_{iz}$ for the three scale axes, divided by the median.

For diffusivity $\kappa$, $M\dot u=-\kappa Lu$. A time step of length $\Delta t$ gives

$$
A u^{n+1} = M u^n,\qquad A=M+hL,\qquad h=\kappa\Delta t.
$$

The reference uses Jacobi-preconditioned conjugate gradients. It solves the same discrete problem and has its **own** time history. It measures stochastic error relative to implicit Euler. It cannot measure how accurately the graph approximates heat on the underlying physical surface.

### Walk on graph probes

[GaussianProbes.cpp](../source/GaussianProbes.cpp) groups connected vertices into fixed neighborhoods of up to eight nodes. Growth follows strong edges. A smaller walk budget reduces the maximum neighborhood size so every exit has at least one launch.

For a probe $B$, write $G=(A_{BB})^{-1}$. The diagonal of $A_{BB}$ includes edges leaving $B$. For $i$ in $B$, define the local contribution $b_i$, stopping probability $p_i$ and external conductance $e_j$.

$$
b_i=\sum_{j\in B}G_{ij}m_j u^n_j,\qquad
p_i=\sum_{j\in B}G_{ij}m_j,\qquad
e_j=\sum_{k\notin B}w_{jk}.
$$

A path arriving at $i$ stops with probability $p_i$ and returns $b_i/p_i$. Otherwise it exits through $j$ with unconditional probability $G_{ij}h e_j$ and chooses an outside neighbor $k$ with probability $w_{jk}/e_j$. These probabilities sum to one by $L\mathbf{1}=0$.

All nodes sharing an exit vertex can use the same sampled continuations. Stratified launches estimate each exit mean, and a path can also supply its first intermediate exit in a different probe. Reconstruction combines $b_i$ with the weighted means. A closed component inside a single probe is solved exactly without walks. This is the discrete counterpart to sharing exits on fixed spheres. The spherical method used in case 9 has a different exit law.

The terminal reports the mass-weighted RMSE, the corresponding launch-only comparison, and the change in the mass-weighted mean. Monte Carlo estimates can drift. Reused paths are correlated. Increasing the frame count at fixed duration changes the implicit step size. The graph time units depend on the sampling density and weights. The scalar palette uses a fixed square-root scale from 0 to 1 across playback. The error bar uses the maximum error across all frames.

The default hot spot is centered on an active splat near the +X side. `--source x,y,z` snaps a world-space position to its nearest active splat. `--radius` is its initial standard deviation as a fraction of the longest half-extent. For thin surfaces close in space this Euclidean initialization may heat both surfaces.

## A grid-free volume PDE

![Variable diffusion at Spot centers with a known analytic reference](gaussian-volume.png)

The [variable-coefficient solver](../source/VariableSolver.cpp) uses the change of unknown and null-collision idea from [Sawhney, Seyb, Jarosz and Crane, Grid-Free Monte Carlo for PDEs with Spatially Varying Coefficients, sections 4–5](https://cs.dartmouth.edu/~wjarosz/publications/sawhneyseyb22gridfree.pdf#page=7).

For $-\nabla\cdot(\alpha\nabla u)+\sigma u=f$, let $s=\sqrt{\alpha}$ and $U=su$. The transformed equation and boundary data are

$$
(-\Delta+q)U=F,\qquad q=\sigma/s^2+\Delta s/s,\qquad F=f/s,\qquad U|_{\partial\Omega}=s g.
$$

`PDESolver::SolveVariable` accepts callbacks for $s,\Delta s,\sigma,f$ and $g$. Provide a finite bound $Q>0$ such that $0\le q\le Q$ throughout the domain. The solver checks sampled values. It cannot certify a global bound for arbitrary callbacks. Negative transformed absorption and advection are outside this implementation.

For a centered ball of radius $r$ the boundary probability is $x/\sinh(x)$, where $x=r\sqrt Q$. An interior event at $p$ contributes the current throughput times $F(p)/Q$. The remaining throughput is multiplied by $1-q(p)/Q$. A WoP connection uses the heat solver's conditioned directions while retaining this radial law. The shared exits are weighted by the ratio of Poisson densities and self-normalized. The boundary shell, finite connection tolerance and finite-sample normalization introduce approximation error.

[GaussianSolver.cpp](../source/GaussianSolver.cpp) maps the active centers into $[-1,1]^3$ and uses a padded cube of half-width $R=1.25$ as the domain. The splats are **query points**. Even an open OBJ or a PLY without a surface can be used. With $Y=y/R$ and $H=1+(1+z/R)^2$ the example sets

$$
s=1+\beta(Y-Y^2/4),\quad q=\frac{2}{R^2H},\quad
\sigma=s^2q-s\Delta s,\quad f=0.
$$

The analytic solution is $u=H/(5s)$. Only its boundary values enter the walk. The code compares the sampled result to interior values after solving. The parameter $\beta$ ranges from 0 to 0.7, keeping $s$ positive. At zero, diffusion is constant and screening remains spatially varying.

## Edge probes for calibrated color

The [mesh-free comparison](Comparison.md) starts from the original fitted PLY values $y$. The weight $m_i$ is the training visibility of splat $i$ relative to mean support, limited to $[0.03,10]$. A weakly observed splat can borrow more of its color from neighbors. For the degree $d_i=\sum_j w_{ij}$, each row of $(M+\lambda L)x=My$ reads

$$
x_i = \frac{m_i y_i + \lambda\sum_j w_{ij}x_j}{m_i+\lambda d_i}.
$$

[GaussianRGB.cpp](../source/GaussianRGB.cpp) integrates the local term and stratifies launches across the remaining weight. A path carries the three RGB components together. On crossing an edge $i\to j$, use the pair $\{i,j\}$ as a probe and enter at $j$. Write $b_i=m_i/\lambda$, $a_i=b_i+d_i$ and $w=w_{ij}$. The probe matrix has diagonal $a_i,a_j$ and off-diagonal $-w$. Row $j$ of its inverse is proportional to $(w,a_i)$. This accounts exactly for all backtracking inside the pair.

| Next event | Unnormalized mass | Contribution or next step |
| --- | --- | --- |
| Stop in this probe | $w b_i + a_i b_j$ | Return $(w b_i y_i + a_i b_j y_j)/(w b_i+a_i b_j)$. |
| Exit through $j$ | $a_i(d_j-w)$ | Sample an outside neighbor of $j$ in proportion to edge weight. |
| Exit through $i$ | $w(d_i-w)$ | Do the same at $i$, excluding $j$. |

These masses sum to $a_i a_j-w^2$, the determinant. A closed two-node component is exact. An isolated node returns its input color. A walk exceeding the step limit reports a failure. It never substitutes a truncated value.

### Reuse and refinement

The full solver orders rows spatially and processes groups of 16 in three passes. The first two rows in each group launch independent paths. The next four may stop at completed rows. The final ten may reuse either earlier pass. The decision precedes the continuation and depends only on row membership. Each cached estimate has the required expectation. Sharing can correlate nearby errors. CPU workers claim tiles through [PDEThreads](../source/PDEThreads.h), and each row has its own seeded stream.

For a small list of graph indices, `QueryRGB` launches only at those indices. Its temporary storage scales with the query count. Paths can visit any splat in the original graph. Scattered requests with fewer than one selected neighbor per row on average skip the cache. The [brush benchmark](WalkOnProbes.md) measures a compact selection on the visible surface.

Case 11 defaults to a **hybrid**. Start with the sampled $x_0$ and let $F$ be the row formula above evaluated simultaneously over all rows. The first sweep sets $x_1=F(x_0)$. Later sweeps use a fixed two-step extrapolation

$$
x_{k+1}=F(x_k)+0.55\left(F(x_k)-x_{k-1}\right).
$$

The screened solution is a fixed point, so the linear error recurrence preserves zero mean when the initial error has zero mean. Individual estimates may overshoot. The display clips to its color range only after solving. Set **Refinement sweeps** to **0** for pure walks, or choose **8** for the default. Changing the number of walks and changing the number of deterministic sweeps have different costs.

The reference solves RGB with Jacobi-preconditioned conjugate gradients. The channels share matrix traversal and keep independent step sizes and convergence tests. Numeric reductions have a fixed order. The interactive comparison uses a fully converged reference. The local editing benchmark caps PCG at the first iteration that meets the requested error.

## RGB restoration and its limits

This section describes **case 10** with uniform fidelity. Case 11 uses the [confidence-weighted variant](#edge-probes-for-calibrated-color) above.

![Spot with injected color noise, the WoP restoration and the original lit surface](restoration-spot.png)

[GaussianDenoise.cpp](../source/GaussianDenoise.cpp) uses one screened graph solve for each RGB channel. For observed color $y$, it minimizes

$$
\lVert c-y\rVert^2+\lambda c^T L c,
\qquad (I+\lambda L)c=y.
$$

Here the observation weights are **one per sample**. A small geometric volume can still carry important color detail. Using physical heat masses in this test over-smoothed small features in a trained scene. Each probe walk carries a three-component value. The solver traces each path once for all three channels. The graph and right-hand side are built exclusively from the observed data.

The restoration graph adds a local color guide. For each node, the guide mixes 25% of its observed color with 75% of a weighted neighbor average. It uses base graph weights times $\exp(-4\|y_i-y_j\|^2)$. Isolated nodes keep their own colors. An edge between guides $g_i,g_j$ is multiplied by $1/(1+(\|g_i-g_j\|/0.22)^6)$. This limits bleeding across markings. Case 11 uses the same guide with visibility-dependent observation weights.

`--noise 0` filters the supplied appearance directly. This is the case 10 default for a PLY, the studio block and the plane. Without an independent clean target, the terminal reports the RGB change and agreement with the implicit solve. Neither is evidence of an improvement in image quality. Use light smoothing for fine detail. Large strengths can blur markings. This filter changes color only and cannot reconstruct missing geometry, compensate for a faulty camera or eliminate geometric floaters.

For Spot, Blub and ordinary OBJ files, the default test adds independent Gaussian noise of standard deviation 0.16 to the active DC colors in RGB space and clamps to [0,1]. The original appearance is held out of graph construction and reconstruction. The rendered result is compared with the original render at the same camera pose, resolution and visibility. This is a **controlled synthetic degradation test**. The supplied colors serve as the target even when they originally came from a trained scene.

With added noise of standard deviation $s_n$, the suggested strength scales with the known variance, $\lambda=\min(3,3(s_n/0.16)^2)$, with a numerical floor of $10^{-8}$. The cap keeps the smoothing from growing indefinitely as noise increases. Direct filtering starts at 0.35. An explicit `--strength` always wins. The program only knows the noise it injects and cannot estimate the noise level of a capture.

### Measurements

[ColorImage.cpp](../source/ColorImage.cpp) measures RGB differences after 8-bit compositing. It includes pixels with accumulated opacity at least 0.05. With normalized RGB and $N$ foreground pixels, $\mathrm{RMSE}=\sqrt{\mathrm{SSE}/(3N)}$ and $\mathrm{PSNR}=10\log_{10}(3N/\mathrm{SSE})$. Lower RMSE and higher PSNR are better. The window shows the current camera score. The terminal pools squared errors over three views at the initial yaw and yaw offsets of −60° and +60°.

The table reports one Release run on Apple Silicon, 384 × 384, seed 1, 64 walks per probe, noise 0.16 and strength 3. The OBJ tests use 32,768 splats. The stripe pattern is more challenging than the cow in this setup.

| Input | Foreground PSNR before | Foreground PSNR after | Gain |
| --- | ---: | ---: | ---: |
| Spot | 23.32 dB | 29.24 dB | +5.92 dB |
| Blub, clownfish colors | 23.91 dB | 27.35 dB | +3.44 dB |

![Clownfish colors with narrow dark borders around the white stripes](restoration-blub.png)

```sh
./build/PDESolver --case restore --mesh spot --save no
./build/PDESolver --case restore --mesh blub --save no
```

### Results across noise levels

A fixed strength of 3 blurred the thin fish markings when the added noise was small. On Blub at noise 0.04, mean gain across seeds 1–5 was −0.88 dB with strength 3 and +2.00 dB with strength 0.1875. Scaling strength with variance helped both models at noise 0.04. At noise 0.08, Spot did slightly better with strength 3. The suggested value is a starting point for other scenes.

A second run checked the suggested strengths with **five separate seeds, 6–10**. The table shows mean changes in three-view foreground PSNR. All 30 validation runs improved on the corrupted input. The smallest gain was +1.92 dB. These runs reuse the same two models and camera poses, so they test sensitivity to random noise and walks.

| Noise | Suggested strength | Spot | Blub |
| ---: | ---: | ---: | ---: |
| 0.04 | 0.1875 | +2.24 dB | +1.95 dB |
| 0.08 | 0.75 | +4.63 dB | +3.31 dB |
| 0.16 | 3 | +5.89 dB | +3.33 dB |

[Per-run measurements](restoration.csv) include the fixed-strength tests (`fixed`), the lower strengths tried for seeds 1–5 (`scaled`) and the fresh runs (`validation`). Gains use the two-decimal PSNR readings from the program. To reproduce a row, use the corresponding model and camera command above with the listed `--noise`, `--strength` and `--seed`. Omit `--strength` to check the default on validation rows.

The [restoration regression test](../tests/TestRestoration.cpp) uses a different seed and smaller scenes. It checks both bundled meshes, deterministic reconstruction across worker counts and reduction of pooled RGB error. The [graph test](../tests/TestGraph.cpp) checks a two-node closed form, two nearby sheets, conservation of the reference and a six-seed convergence study. The [volume test](../tests/TestVariable.cpp) includes nonzero forcing and a nonconstant diffusion coefficient.

## Input format

`--mesh` accepts a bundled name, a triangulatable OBJ surface, or a [Graphdeco-style 3DGS PLY](https://github.com/graphdeco-inria/gaussian-splatting/blob/main/scene/gaussian_model.py). Cases 1–7 require a closed OBJ. The OBJ sampler supports a single UV texture supplied as PNG or JPEG. Spot and Blub ship with textures. For Blub, choose `clownfish` or `original`. Select `none` for neutral color. Splats sampled from an OBJ keep the same positions across PDE seeds.

The [PLY reader](../source/GaussianPLY.cpp) accepts ASCII or binary little-endian PLY 1.0 with vertex records first and floating-point attributes.

| Properties | Interpretation |
| --- | --- |
| `x`, `y`, `z` | World-space center |
| `scale_0` … `scale_2` | Natural logarithms of the three positive axis lengths |
| `rot_0` … `rot_3` | Quaternion in w, x, y, z order, normalized on load |
| `opacity` | Logit, converted with the sigmoid |
| `f_dc_0` … `f_dc_2` | Constant RGB spherical harmonic coefficients |
| `f_rest_*` | Optional complete channel-major coefficients, 9, 24 or 45 scalars for degrees 1, 2 or 3 |
| `boundary`, `conductivity` | Optional scalar edge cue in [0,1] and positive material coefficient |
| `pde_confidence` | Training visibility in the two fitted case 11 inputs. Optional for other PLYs. The editor preserves it. Numbered cases omit it on export. |

The reader rejects ordinary XYZ/RGB point clouds, incomplete SH bands and compressed splat formats. The binary export writes 32-bit 3DGS fields, placeholder zero normals, the optional graph attributes and the new DC colors. Extra optimizer fields, comments, face records and unknown custom metadata are dropped. Keep the original model. The app rejects output paths that would replace the input.

All scene points and rotations must be finite. A graph needs at least one splat with opacity at least 0.02. Outlier centers can affect automatic camera framing. Use a smaller camera zoom for clipped views. Large files need memory for the graph and live playback. A 31-frame preview stores about 496 bytes per active splat in scalar frame values alone. Scripted heat exports retain only the final result and the global error scale.

## Scripted examples

```sh
./build/PDESolver --case gaussian --mesh blub --frames 31 --duration 18 --out results/fish-heat
./build/PDESolver --case gaussian-volume --mesh spot --variation 0.5 --walks 64 --out results/volume
./build/PDESolver --case gaussian-volume --mesh spot --method wos --walks 64 --save no
./build/PDESolver --case restore --mesh blub --texture original --out results/blue
./build/PDESolver --case restore --mesh model.ply --noise 0 --strength 0.35 --out results/filtered
```

For identical builds and seeds, changing `--threads` only changes which worker claims a task. Path reductions have fixed order. The reference solve and the stochastic solve have separate state. The RGB experiment includes both costs in the reported solve time.

## Model and display credits

The [studio data and attribution](../scenes/mesh/studio/README.md) cover the CAD mesh, Canon photographs and camera data adapted from [T-LESS](https://cmp.felk.cvut.cz/t-less/) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [plane and palette](../scenes/mesh/plane-README.txt) were made for this project.

[Blub and Spot](https://www.cs.cmu.edu/~kmcrane/Projects/ModelRepository/) are by Keenan Crane under [CC0](https://creativecommons.org/publicdomain/zero/1.0/). The bundled [Blub notice](../scenes/mesh/blub-README.txt) and [Spot notice](../scenes/mesh/spot-README.txt) describe the originals. The clownfish colors are evaluated on Blub's surface by this project. The preview uses a rasterized ASCII subset of [IBM Plex Sans and Mono](https://github.com/IBM/plex) under the [SIL Open Font License 1.1](../source/display/OFL.txt).
