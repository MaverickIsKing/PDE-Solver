#include "HeatDemo.h"
#include "PDEConsole.h"
#include "Scene.h"
#include <chrono>
#include <cmath>
#include <iostream>

namespace PDEConsole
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
	if (c.IsHeat())
		PDEImage::PrintAnimationStats(frames);
	frames.back().PrintStats();
	if (c.saveFiles)
		frames.back().Save(c.out);
	else
		std::cout << "No files saved.\n";
#ifdef PDE_WITH_MINIFB
	if (interactive)
	{
		PDEImage::Show(std::string(problems[c.kind]) + " " + c.MethodName(), frames);
	}
#else
	(void)interactive;
#endif
}

bool RunHeat(Config& c, const PDESolver& solver, const PDESlice& slice, bool interactive)
{
	HeatDemo demo(solver, slice);
	const auto cubePath = c.meshDirectory / "cube.obj";
	const bool cube = c.kind == PULSE && fs::is_regular_file(cubePath) && fs::equivalent(c.mesh, cubePath);
	for (;;)
	{
		auto options = c.heat;
		options.workers = c.workers;
		options.sampling = c.Sampling();
		if (c.kind == HEAT)
			Present(c, interactive, demo.Gaussian(options));
		else
			Present(c, interactive, demo.Pulse(options, c.pulse, {cube, c.saveFiles}));
		if (!interactive || !c.IsIntegrated())
			return true;
		const auto replay = AskReplay(c);
		if (!replay)
			return false;
		if (!*replay)
			return true;
	}
}

// Load the boundary first so the interactive slice prompt can show this mesh's X range.
bool RunSolver(Config& c, bool interactive)
{
	Scene scene;
	SceneObject* boundary = scene.CreateSceneObject(Vector3f(0), Vector3f(0), 1.0f);
	boundary->CreatePrimitivesFromMesh(c.mesh.string(), true);
	const PDESolver solver(*boundary);
	const auto box = solver.GetBVH().GetBounds();
	if (interactive && !AskSettings(c, box))
		return false;
	const double x = c.slice.value_or((double(box.min.x) + box.max.x) * 0.5);
	if (c.IsHeat())
		return RunHeat(c, solver, solver.MakeSlice(c.heatSize, x), interactive);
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
} // namespace PDEConsole

int main(int argc, char** argv)
try
{
	using namespace PDEConsole;
	Config c;
	const fs::path meshes = "scenes/mesh";
	c.meshDirectory = fs::absolute(argv[0]).parent_path() / meshes;
	if (!fs::is_regular_file(c.meshDirectory / "spot_smooth.obj"))
		c.meshDirectory = meshes;
	c.mesh = c.meshDirectory / "spot_smooth.obj";

	if (argc > 1)
	{
		if (argc == 2 && std::string(argv[1]) == "--help")
		{
			PrintHelp();
			return 0;
		}
		ParseArguments(c, argc, argv);
		RunSolver(c, false);
		return 0;
	}

	std::cout << "PDESolver | CPU\n"
	          << "Press Enter to accept the setting in brackets. Type Q at any prompt to quit.\n"
	          << "Working directory: " << fs::current_path().string() << '\n';
	for (;;)
	{
		// Only a successful solve should replace the previous defaults.
		Config next = c;
		if (!AskMesh(next))
			break;
		try
		{
			if (!RunSolver(next, true))
				break;
			c = next;
		}
		catch (const std::exception& error)
		{
			std::cout << "Could not complete the solve. " << error.what() << '\n';
			continue;
		}
		if (!AskYesNo("\nSet up another solve with these values as defaults?").value_or(false))
			break;
	}
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << "PDESolver: " << e.what() << '\n';
	return 1;
}
