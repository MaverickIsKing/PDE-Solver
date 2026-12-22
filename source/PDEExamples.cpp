#include "PDESettings.h"
#include "PDEImage.h"
#include "PDEPreview.h"
#include "Scene.h"
#include <chrono>
#include <stdexcept>

namespace PDEApp
{
// Each example supplies exact boundary values. Only the CLI evaluates that
// function at interior points to measure the error after the walks finish.
PDESolver::Problem GetProblem(const Config& c, const AABB& box)
{
	// Normalize the new examples by the longest half-extent, so their
	// controls have the same meaning for OBJ files in different units.
	const Vector3d half = (Vector3d(box.max) - Vector3d(box.min)) * 0.5;
	const Vector3d center = Vector3d(box.min) + half;
	const double length = std::max({half.x, half.y, half.z});
	PDESolver::Problem problem;
	if (c.kind == SCREENED)
	{
		// Both exponentials solve the homogeneous screened equation.
		problem.absorption = c.absorption / (length * length);
		problem.source = 0.2 * problem.absorption;
		problem.boundary = [center, length, k = std::sqrt(c.absorption)](const Vector3d& p) {
			const Vector3d q = (p - center) / length;
			return 0.2 + 0.4 * (std::exp(k * (q.z - 1)) + std::exp(-k * (q.y + 1)));
		};
	}
	else if (c.kind == ADVECTION)
	{
		// The second Y derivative balances drift times the first Z derivative.
		problem.drift.z = c.drift / length;
		problem.boundary = [center, length, drift = c.drift](const Vector3d& p) {
			const Vector3d q = (p - center) / length;
			return 0.5 + 0.25 * q.z + 0.125 * drift * q.y * q.y;
		};
	}
	else if (c.kind == ANISOTROPIC)
	{
		// D_y * u_yy + u_zz = 0, even when diffusion along Y differs.
		problem.diffusion.y = c.diffusion;
		problem.boundary = [center, length, d = c.diffusion](const Vector3d& p) {
			const Vector3d q = (p - center) / length;
			return 0.45 + 0.25 * q.z + 0.45 * (q.y * q.y - d * q.z * q.z) / std::max(d, 1.0);
		};
	}
	else if (c.kind == CONSTANT)
		problem.boundary = [](const Vector3d&) { return 1.0; };
	else
	{
		problem.source = c.kind == POISSON ? 3.0 : 0.0;
		problem.boundary = [source = problem.source](const Vector3d& p) {
			// Delta(|p|^2) = 6 in three dimensions.
			return 0.45 + 0.32 * p.z + 0.25 * (p.y * p.y - p.x * p.x) - source * glm::dot(p, p) / 6.0;
		};
	}
	return problem;
}

// The comparison frames borrow both the slice and the numerical results.
void Present(const Config& c, bool interactive, const std::vector<PDEImage>& frames)
{
	frames.back().PrintStats();
	if (c.saveFiles)
		frames.back().Save(c.out);
	else
		std::cout << "No files saved.\n";
	if (interactive && PDEPreview::Available())
	{
		const auto& sampling = c.kind == HEAT ? c.heat.sampling : c.options;
		PDEPreview::Show(PDEImage::Preview(problems[c.kind], frames, sampling, c.workers));
	}
}

void RunHeat(const Config& c, const PDESolver& solver, const PDESlice& slice, bool interactive)
{
	// Start at the slice point furthest from the boundary. This keeps the
	// heat source inside concave meshes even if the box center lies outside.
	Vector3d center = slice.points.front(), nearest;
	double best = -1;
	for (const auto& p : slice.points)
	{
		const double distance = solver.GetBVH().ClosestPoint(p, nearest);
		if (distance > best)
		{
			center = p;
			best = distance;
		}
	}
	const auto bounds = solver.GetBVH().GetBounds();
	const Vector3d extent = Vector3d(bounds.max) - Vector3d(bounds.min);
	const double length = 0.5 * std::max({extent.x, extent.y, extent.z});
	auto options = c.heat;
	options.diffusivity *= length * length;
	options.workers = c.workers;

	// The walk sees the Gaussian at t = 0 and on the mesh boundary.
	// Evaluate the interior reference at positive times only after solving.
	const double variance = 0.15 * 0.15 * length * length;
	const auto exact = [center, variance, alpha = options.diffusivity](const Vector3d& p, double t) {
		const double spread = variance + 2 * alpha * t;
		const double ratio = variance / spread;
		return ratio * std::sqrt(ratio) * std::exp(-glm::dot(p - center, p - center) / (2 * spread));
	};
	const PDESolver::HeatProblem problem{[&](const Vector3d& p) { return exact(p, 0); }, exact};
	const bool probes = options.sampling.method == PDESolver::WALK_ON_PROBES;
	std::cout << "CPU 3D heat " << (probes ? "WoP" : "WoS") << " | " << slice.points.size() << " queries | " << options.frames
	          << " frames | t = 0 to " << options.duration << " | " << options.sampling.walks
	          << (probes ? " walks per probe | seed " : " walks per query | seed ") << options.sampling.seed
	          << " | CPU threads " << c.workers << std::endl;
	const auto start = std::chrono::steady_clock::now();
	const auto result = solver.SolveHeat(problem, slice, options);
	const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	std::cout << "Solve time " << seconds << " s | " << result.frames.back().paths
	          << " paths shared across frames | " << result.steps << " sphere samples\n";
	if (probes)
		std::cout << result.frames.back().probes << " probes | " << result.frames.back().reused << " reused exits\n";
	std::vector<PDEImage> frames;
	frames.reserve(result.frames.size());
	for (int i = 0; i < options.frames; ++i)
	{
		const double t = options.duration * (double(i) / (options.frames - 1));
		frames.emplace_back(slice, result.frames[i], [&](const Vector3d& p) { return exact(p, t); }, t);
	}
	PDEImage::ShareScales(frames);
	Present(c, interactive, frames);
}

bool RunMesh(Config& c, bool interactive)
{
	if (c.IsPLY())
		throw std::invalid_argument("Select a Gaussian case (8, 9 or 10) for a 3DGS PLY.");

	// A slice needs a closed boundary. Load it before asking for its X position.
	Scene scene;
	SceneObject* boundary = scene.CreateSceneObject(Vector3f(0), Vector3f(0), 1.0f);
	boundary->CreatePrimitivesFromMesh(c.mesh.string(), true);
	const PDESolver solver(*boundary);
	const auto box = solver.GetBVH().GetBounds();
	if (interactive && (!AskSettings(c, box) || !AskSamplingAndSave(c)))
		return false;
	const double x = c.slice.value_or((double(box.min.x) + box.max.x) * 0.5);
	if (c.kind == HEAT)
	{
		RunHeat(c, solver, solver.MakeSlice(c.heatSize, x), interactive);
		return true;
	}
	const auto slice = solver.MakeSlice(c.size, x);
	const auto problem = GetProblem(c, box);
	std::cout << "CPU " << (c.options.method == PDESolver::WALK_ON_SPHERES ? "WoS" : "WoP") << " | "
	          << slice.points.size() << " queries | " << c.options.walks << " walks per "
	          << (c.options.method == PDESolver::WALK_ON_SPHERES ? "query" : "probe") << " | seed "
	          << c.options.seed << " | CPU threads " << c.workers << std::endl;
	const auto start = std::chrono::steady_clock::now();
	const auto result = solver.Solve(problem, slice.points, c.options, c.workers);
	const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	std::cout << "Solve time " << seconds << " s | " << result.paths << " paths";
	if (result.probes)
		std::cout << " | " << result.probes << " probes | " << result.reused << " reused exits";
	std::cout << '\n';
	std::vector<PDEImage> frames;
	frames.emplace_back(slice, result, problem.boundary);
	Present(c, interactive, frames);
	return true;
}
} // namespace PDEApp
