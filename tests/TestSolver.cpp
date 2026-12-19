#include "PDESolver.h"
#include "PDEKernel.h"
#include "PDESampler.h"

#include <atomic>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace
{

// Exceptions keep checks active in Visual Studio Release builds as well.
void Check(bool valid, const char* message)
{
	if (!valid)
		throw std::runtime_error(message);
}

void CheckNear(double value, double target, double tolerance, const char* name)
{
	if (!(std::abs(value - target) <= tolerance))
		throw std::runtime_error(std::string(name) + " expected " + std::to_string(target) + ", got " +
		                         std::to_string(value));
}

void TestGeometry(const BVH& cube)
{
	// The positive-X ray from the origin hits the shared diagonal of two
	// triangles. The parity test must count that hit exactly once.
	Check(cube.Contains({0, 0, 0}), "Cube center should be inside");
	Check(!cube.Contains({-2, 0, 0}), "Ray crossing both cube faces should be outside");
	Check(!cube.Contains({0, 1.1, 0}), "Ray missing cube should be outside");

	Vector3d q;
	CheckNear(cube.ClosestPoint({-0.8, 0.3, 0.2}, q), 0.2, 1e-12, "Face distance");
	CheckNear(glm::length(q - Vector3d(-1, 0.3, 0.2)), 0, 1e-12, "Face projection");
	CheckNear(cube.ClosestPoint({2, 2, 0}, q), std::sqrt(2.0), 1e-12, "Edge distance");
	CheckNear(cube.ClosestPoint({2, 2, 2}, q), std::sqrt(3.0), 1e-12, "Vertex distance");
}

// Both algorithms must see exactly the same transformed world geometry.
// Also exercise the original ray API on a tree built for PDE queries.
void TestTransformedCube(const char* pMeshPath)
{
	SceneObject object(Vector3f(3, -1, 2), Vector3f(0), 2.0f);
	object.CreatePrimitivesFromMesh(pMeshPath, true);
	const BVH tree(object, BVH::MIDDLE_SPLIT);
	Vector3d nearest;
	Check(tree.Contains({3, -1, 2}), "Translated center");
	Check(!tree.Contains({0, 0, 0}), "Object transform missing");
	CheckNear(tree.ClosestPoint({4, -1, 2}, nearest), 1.0, 1e-12, "Scaled cube");
	Intersection isect;
	Primitive* pHit = tree.RayIntersect({Vector3f(4, -1, 2), Vector3f(1, 0, 0)}, isect);
	Check(pHit && pHit->GetSceneObject() == &object, "Ray hit the wrong object");
	CheckNear(glm::length(Vector3d(isect.position) - nearest), 0, 1e-12, "Ray and nearest face disagree");
}

void TestSampling()
{
	PDESampler sampler(1729);
	constexpr int count = 65536;
	// Harmonic measure reproduces every harmonic polynomial. These moments
	// detect a centered-only sampler, a flipped axis or an incorrect CDF.
	for (Vector3d a : {Vector3d(0), Vector3d(0.24, -0.32, 0.3), Vector3d(-0.55, 0, 0)})
	{
		Vector3d mean(0);
		double second = 0;
		for (int i = 0; i < count; ++i)
		{
			const Vector3d n = sampler.SampleExit(a);
			CheckNear(glm::length(n), 1, 1e-12, "Exit radius");
			mean += n;
			second += n.x * n.x - n.y * n.y;
		}
		CheckNear(glm::length(mean / double(count) - a), 0, 0.018, "Mean exit point");
		CheckNear(second / count, a.x * a.x - a.y * a.y, 0.015, "Harmonic second moment");
	}
}

void TestScreenedKernel()
{
	CheckNear(PDEKernel::LogCenterWeight(0), 0, 0, "Zero absorption");
	CheckNear(PDEKernel::LogCenterWeight(1000), std::log(2000.0) - 1000, 1e-12, "Strong absorption");
	CheckNear(PDEKernel::RadialLoss(0, 1e-16, 0.25) / 1e-16, 0.125, 1e-14, "Weak absorption");

	// exp(k*z) solves the homogeneous screened equation. Integrate the
	// corrected density independently of the sampler, including near the
	// largest permitted offset and screening strength on a probe.
	constexpr int count = 2048;
	for (double k : {0.1, 2.0})
		for (double a : {-0.599, 0.0, 0.599})
		{
			double sum = 0;
			for (int i = 0; i <= count; ++i)
			{
				const double z = 2.0 * i / count - 1;
				const Vector3d n(std::sqrt(1 - z * z), 0, z);
				const double invPdf = std::pow(1 + a * a - 2 * a * z, 1.5) / (1 - a * a);
				const double logWeight = PDEKernel::LogExitWeight(k * k, {0, 0, a}, n, invPdf);
				Check(std::isfinite(logWeight) && logWeight <= 0, "Invalid absorption factor");
				const int weight = (i == 0 || i == count) ? 1 : (i % 2 ? 4 : 2);
				sum += weight * std::exp(k * z + logWeight) / invPdf;
			}
			CheckNear(sum / (3 * count), std::exp(k * a), 1e-7, "Screened Poisson integral");
		}
}

void TestBoundary(const PDESolver& solver, PDESolver::Options options)
{
	const PDESolver::Problem linear{[](const Vector3d& p) { return p.x; }};
	options.epsilon = 0.001;
	auto result = solver.Solve(linear, {{-1, 0, 0}, {0.9996, 0, 0}}, options);
	Check(result.values.size() == 2, "Missing boundary results");
	CheckNear(result.values[0], -1, 1e-12, "Dirichlet boundary");
	CheckNear(result.values[1], 1, 1e-12, "Epsilon shell projection");

	bool rejected = false;
	try
	{
		solver.Solve(linear, {{2, 0, 0}}, options);
	}
	catch (const std::exception&)
	{
		rejected = true;
	}
	Check(rejected, "Exterior points must be rejected");
}

void TestFields(const PDESolver& solver, PDESolver::Options options)
{
	// A mix of probe centers and off-center queries also checks output order.
	const std::vector<Vector3d> points{{0.25, -0.2, 0.1}, {0.7, 0, 0}, {0, 0, 0}, {-0.65, 0, 0}};
	const bool probes = options.method == PDESolver::WALK_ON_PROBES;
	const PDESolver::Problem constant{[](const Vector3d&) { return 2.0; }};
	auto flat = solver.Solve(constant, points, options);
	Check(flat.values.size() == points.size(), "Missing constant field values");
	for (double v : flat.values)
		CheckNear(v, 2, 1e-12, "Constant field");

	options.walks = 4096;
	for (double source : {0.0, 3.0})
	{
		// In 3D, Laplacian(|x|^2) = 6. The remaining terms are harmonic.
		auto exact = [source](const Vector3d& p) {
			return 0.45 + 0.25 * p.x + 0.1 * (p.y * p.y - p.z * p.z) - source * glm::dot(p, p) / 6;
		};
		const PDESolver::Problem problem{exact, source};
		const auto result = solver.Solve(problem, points, options);
		Check(result.values.size() == points.size(), "Missing interior results");
		Check(result.paths == (probes ? result.probes : points.size()) * options.walks, "Incorrect walk budget");
		if (probes)
		{
			Check(result.reused > 0, "Expected intermediate probe exits");
			Check(result.startsOnly.size() == points.size(), "Missing paired comparison");
		}
		// Fixed seed, with tolerance for Monte Carlo sampling and shell error.
		for (std::size_t i = 0; i < points.size(); ++i)
		{
			const double target = exact(points[i]);
			CheckNear(result.values[i], target, 0.04, "Manufactured solution");
			if (probes)
				CheckNear(result.startsOnly[i], target, 0.04, "Starts-only solution");
		}
		if (source == 0)
		{
			const auto repeat = solver.Solve(problem, points, options);
			Check(result.values == repeat.values && result.startsOnly == repeat.startsOnly,
			      "Same seed must reproduce the same solution");
		}
	}
}

void TestWorkers(const PDESolver& solver, PDESolver::Options options)
{
	// Enough launches for multiple batches and a partial last batch.
	const auto slice = solver.MakeSlice(14, 0);
	options.walks = 131;
	options.seed = 2026;
	const auto caller = std::this_thread::get_id();
	std::atomic<bool> sawWorker{false};
	const PDESolver::Problem problem{[&](const Vector3d& p) {
		if (std::this_thread::get_id() != caller)
			sawWorker.store(true, std::memory_order_relaxed);
		return p.x + 0.25 * p.y * p.z;
	}, 1.0};

	const auto serial = solver.Solve(problem, slice.points, options, 1);
	Check(serial.paths > 8192 && !sawWorker, "Expected a serial multi-batch solve");
	const auto parallel = solver.Solve(problem, slice.points, options, 3);
	Check(sawWorker, "No worker thread evaluated the boundary");
	Check(serial.values == parallel.values && serial.startsOnly == parallel.startsOnly,
	      "Worker count changed the steady field");
	Check(serial.probes == parallel.probes && serial.paths == parallel.paths && serial.reused == parallel.reused,
	      "Worker count changed steady walk statistics");

	// Exceptions in a worker must reach the caller after all workers join.
	const PDESolver::Problem failing{[](const Vector3d&) -> double { throw std::domain_error("boundary"); }};
	try
	{
		solver.Solve(failing, slice.points, options, 3);
		throw std::runtime_error("Missing boundary exception");
	}
	catch (const std::domain_error& error)
	{
		Check(std::string(error.what()) == "boundary", "Wrong worker exception");
	}

	try
	{
		solver.Solve(problem, {{0, 0, 0}}, options, 0);
	}
	catch (const std::invalid_argument&)
	{
		return;
	}
	throw std::runtime_error("Zero workers were accepted");
}

void TestCoefficients(const PDESolver& solver, PDESolver::Options options)
{
	const std::vector<Vector3d> points{{0, 0, 0}, {0.2, -0.1, 0.1}, {0.72, 0.1, 0}, {-0.68, 0, 0.1}};
	options.walks = 4096;
	const auto checkField = [&](const PDESolver::Problem& problem, double tolerance, const char* name) {
		const auto result = solver.Solve(problem, points, options);
		const bool probes = options.method == PDESolver::WALK_ON_PROBES;
		if (probes)
			Check(result.reused > 0, "No reused exits in coefficient test");
		for (size_t i = 0; i < points.size(); ++i)
		{
			const double exact = problem.boundary(points[i]);
			CheckNear(result.values.at(i), exact, tolerance, name);
			if (probes)
				CheckNear(result.startsOnly.at(i), exact, tolerance, name);
		}
	};

	// Constant data equal to source/absorption must stay constant even
	// when a large absorption coefficient forces smaller probes.
	checkField({[](const Vector3d&) { return 0.5; }, 8.0, 16.0}, 1e-12, "Screened equilibrium");
	checkField({[](const Vector3d& p) { return 0.2 + 0.6 * std::exp(1.5 * (p.x - 1)); },
	            0.45, 2.25}, 0.025, "Screened Poisson");

	// A drift along two axes fixes the sign of the first derivative.
	PDESolver::Problem transport{[](const Vector3d& p) {
		return 0.35 + 0.25 * (p.z - p.x) + 0.25 * p.y * p.y;
	}};
	transport.drift = {-1, 0, 1};
	checkField(transport, 0.04, "Advection-diffusion");

	// 2*u_xx + 0.5*u_yy cancels. The remaining -u_zz equals 0.6.
	PDESolver::Problem diffusion{[](const Vector3d& p) {
		return 0.5 + 0.1 * (p.x * p.x - 4 * p.y * p.y) - 0.3 * p.z * p.z;
	}, 0.6};
	diffusion.diffusion = {2, 0.5, 1};
	checkField(diffusion, 0.035, "Anisotropic Poisson");
}

void TestInvalidCoefficients(const PDESolver& solver)
{
	const PDESolver::Problem flat{[](const Vector3d&) { return 1.0; }};
	const auto reject = [&](const PDESolver::Problem& problem) {
		try
		{
			solver.Solve(problem, {{0, 0, 0}}, {});
		}
		catch (const std::invalid_argument&)
		{
			return;
		}
		throw std::runtime_error("Invalid coefficients were accepted");
	};
	auto bad = flat;
	bad.diffusion.y = 0;
	reject(bad);
	bad = flat;
	bad.absorption = -1;
	reject(bad);
	bad = flat;
	bad.drift.x = std::numeric_limits<double>::infinity();
	reject(bad);
	bad.drift.x = 1;
	bad.source = 3;
	reject(bad);
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass scenes/mesh/cube.obj as the test fixture");
	SceneObject cube(Vector3f(0), Vector3f(0), 1.0f);
	cube.CreatePrimitivesFromMesh(argv[1], true);
	const PDESolver solver(cube);
	TestGeometry(solver.GetBVH());
	TestTransformedCube(argv[1]);
	TestSampling();
	TestScreenedKernel();
	TestInvalidCoefficients(solver);
	for (PDESolver::Method method : {PDESolver::WALK_ON_SPHERES, PDESolver::WALK_ON_PROBES})
	{
		PDESolver::Options options;
		options.method = method;
		TestBoundary(solver, options);
		TestFields(solver, options);
		TestWorkers(solver, options);
		TestCoefficients(solver, options);
	}
	std::cout << "Cube geometry, sampling, WoS and WoP tests passed.\n";
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << "PDE test failed: " << e.what() << '\n';
	return 1;
}
