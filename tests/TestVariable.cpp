#include "GaussianSolver.h"
#include "Scene.h"
#include "TestChecks.h"

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass the cube OBJ path");
	Scene scene;
	auto* cube = scene.CreateSceneObject(Vector3f(0), Vector3f(0), 1);
	cube->CreatePrimitivesFromMesh(argv[1], true);
	const PDESolver solver(*cube);
	const std::vector<Vector3d> points{{0, 0, 0}, {0.2, 0.4, 0.1}, {0.1, -0.4, 0.6}, {1, 0, 0}};
	auto s = [](const Vector3d& p) { return 1 + 0.1 * p.y * p.y; };
	// U = 2 stays constant through every null event when F = 2q,
	// including a path whose throughput reaches zero. Exercise both
	// small- and large-ball screened Green function sampling branches.
	for (double Q : {0.75, 16.0})
	{
		const auto coefficients = [&](const Vector3d& p) {
			const double q = Q * (p.x > 0 ? 1 : 0.75), root = s(p);
			return PDESolver::Coefficients{root, 0.2, root * (q * root - 0.2), 2 * q * root};
		};
		const auto exact = [&](const Vector3d& p) { return 2 / s(p); };
		const PDESolver::VariableProblem problem{coefficients, exact, Q};
		for (auto method : {PDESolver::WALK_ON_PROBES, PDESolver::WALK_ON_SPHERES})
		{
			PDESolver::Options sampling{method, 128};
			auto result = solver.SolveVariable(problem, points, sampling, 3);
			Check(result.volumeEvents != 0, "Variable PDE did not sample the volume");
			for (size_t i = 0; i < points.size(); ++i)
				Check(std::abs(result.values[i] - exact(points[i])) < 1e-11, "Transformed source/absorption mismatch");
			const auto serial = solver.SolveVariable(problem, points, sampling);
			Check(result.values == serial.values && result.startsOnly == serial.startsOnly &&
			      result.volumeEvents == serial.volumeEvents, "Variable solves depend on scheduling");
		}
	}

	// A nonconstant volume forcing checks the radial law independent of
	// the Gaussian example. u = |p|^2 has Laplacian 6 throughout the box.
	const auto quadratic = [](const Vector3d& p) { return glm::dot(p, p); };
	const auto source = [&](const Vector3d& p) {
		return PDESolver::Coefficients{1, 0, 10, 10 * quadratic(p) - 6};
	};
	for (auto method : {PDESolver::WALK_ON_PROBES, PDESolver::WALK_ON_SPHERES})
	{
		const auto result = solver.SolveVariable({source, quadratic, 10}, points, {method, 4096}, 3);
		for (size_t i = 0; i < points.size(); ++i)
			Check(std::abs(result.values[i] - quadratic(points[i])) < 0.055, "Radial sampling regression");
	}
	PDESolver::VariableProblem invalid{source, quadratic, 9};
	ExpectError([&] { solver.SolveVariable(invalid, points, {}); }, "Accepted an invalid majorant");
	invalid.coefficients = [](const Vector3d&) { return PDESolver::Coefficients{0, 1, 0, 0}; };
	ExpectError([&] { solver.SolveVariable(invalid, points, {}); }, "Accepted zero diffusion");
	invalid.coefficients = [](const Vector3d&) { return PDESolver::Coefficients{1, -1, 0, 0}; };
	ExpectError([&] { solver.SolveVariable(invalid, points, {}); }, "Accepted negative effective absorption");
	ExpectError([&] { solver.SolveVariable(invalid, {{1.5, 0, 0}}, {}); }, "Accepted an exterior query");
	// Close pairs share spherical probes inside the box.
	auto splats = GaussianScene::FromMesh(*cube, 144);
	for (size_t i = 0; i < 144; ++i)
	{
		auto nearby = splats.splats[i];
		nearby.center *= 0.97f;
		splats.splats.push_back(nearby);
	}
	const auto low = GaussianSolver::SolveVolume(splats, {PDESolver::WALK_ON_PROBES, 8}, 2, 0.5, argv[1]);
	const auto high = GaussianSolver::SolveVolume(splats, {PDESolver::WALK_ON_PROBES, 256}, 2, 0.5, argv[1]);
	Check(high.probes < high.active.size() && high.reused > 0 && high.volumeEvents > 0,
	      "Volume probes failed to share samples");
	std::cout << "Volume RMSE against exact: 8 walks " << low.frames.back().rmse
	          << ", 256 walks " << high.frames.back().rmse << '\n';
	Check(high.frames.back().rmse < low.frames.back().rmse && high.frames.back().rmse < 0.045,
	      "Insufficient convergence on the variable-coefficient PDE");
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}
