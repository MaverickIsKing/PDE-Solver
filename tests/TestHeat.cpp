#include "PDESolver.h"
#include "PDESampler.h"
#include <stdexcept>

namespace
{
void Check(bool valid, const char* message)
{
	if (!valid)
		throw std::runtime_error(message);
}

// Check the two random inputs independently of any manufactured solution.
// The Laplace transform of the sphere exit time also appears in screened WoS.
void TestHeatSampler()
{
	PDESampler rng(2026);
	constexpr int samples = 100000;
	double mean = 0, square = 0, transform = 0;
	for (int i = 0; i < samples; ++i)
	{
		const double t = rng.SampleHeatExitTime();
		Check(t > 0 && std::isfinite(t), "Invalid exit time");
		mean += t;
		square += t * t;
		transform += std::exp(-9 * t);
	}
	mean /= samples;
	Check(std::abs(mean - 1.0 / 6) < 0.002, "Mean exit time");
	Check(std::abs(square / samples - mean * mean - 1.0 / 90) < 0.0006, "Exit time variance");
	Check(std::abs(transform / samples - 3 / std::sinh(3.0)) < 0.003, "Exit time transform");

	// Integrate r^2 against the spectral heat kernel analytically. Check
	// both samplers, including the switch from images to the sine series.
	for (double t : {0.02, 0.08, 0.1, 0.3})
	{
		double mass = 0, moment = 0, observed = 0;
		for (int n = 1; n <= 20; ++n)
		{
			const double k = n * glm::pi<double>();
			const double weight = (n % 2 ? 1 : -1) * std::exp(-k * k * t);
			mass += weight;
			moment += weight * (1 - 6 / (k * k));
		}
		for (int i = 0; i < samples; ++i)
		{
			const double r = rng.SampleHeatRadius(t);
			Check(r >= 0 && r < 1, "Interior sample escaped the sphere");
			observed += r * r;
		}
		Check(std::abs(observed / samples - moment / mass) < 0.004, "Conditional heat radius");
	}

	// For a harmonic h, the first angular moment of h(a+r*v)/h(a)
	// equals r/3 times the gradient of log h at a.
	const Vector3d a(0.48, 0.27, 0.25), n(1, 0, 0);
	const double r = 0.32;
	const Vector3d gradient = 3.0 * (n - a) / glm::dot(n - a, n - a) - 2.0 * a / (1 - glm::dot(a, a));
	Vector3d meanDirection(0);
	for (int i = 0; i < samples; ++i)
	{
		const Vector3d v = rng.SampleProbeDirection(a, r, n);
		Check(std::abs(glm::length(v) - 1) < 1e-12, "Conditioned step length");
		meanDirection += v;
	}
	Check(glm::length(meanDirection / double(samples) - (r / 3) * gradient) < 0.015, "Probe direction bias");
}

// u(x,t) = x^2 + 2*kappa*t tests diffusion perpendicular to the slice.
// Long walks must use the time remaining on arrival at the actual mesh.
void TestBoundary(const PDESolver& solver, PDESolver::Method method)
{
	PDESolver::HeatOptions options{0.4, 1.5, 7};
	options.sampling.method = method;
	options.sampling.walks = 24000;
	options.workers = 3;
	const auto initial = [](const Vector3d& p) { return p.x * p.x; };
	const auto exact = [&](const Vector3d& p, double t) { return initial(p) + 2 * options.diffusivity * t; };
	const auto boundary = [&](const Vector3d& p, double t) {
		const auto a = glm::abs(p);
		Check(std::abs(std::max({a.x, a.y, a.z}) - 1) < 1e-10, "Boundary sampled off the mesh");
		Check(t >= 0 && t <= options.duration, "Boundary sampled outside time interval");
		return exact(p, t);
	};
	// The first two queries share one probe but start at different radii.
	// The third gets a separate probe. The fourth is in the boundary shell.
	const std::vector<Vector3d> points{{0, 0, 0}, {0.55, 0.1, 0}, {0.75, -0.3, 0.2}, {0.9999, 0, 0}};
	const auto heat = solver.SolveHeat({initial, boundary}, points, options);
	Check(heat.frames[0].paths == 0, "Time zero should use the initial condition directly");
	for (size_t q = 0; q < points.size(); ++q)
		Check(heat.frames[0].values.at(q) == initial(points[q]), "Initial condition");
	for (int i = 1; i < options.frames; ++i)
	{
		const double t = options.duration * i / (options.frames - 1);
		const auto& frame = heat.frames[i];
		const bool probes = method != PDESolver::WALK_ON_SPHERES;
		Check(frame.probes == (probes ? 2u : 0u), "Off-center query did not share a probe");
		Check(frame.paths == (probes ? 2u : 3u) * options.sampling.walks, "Wrong heat path count");
		Check(frame.values[3] == exact({1, 0, 0}, t), "Incorrect boundary projection");
		for (size_t q = 0; q < 3; ++q)
			Check(std::abs(frame.values[q] - exact(points[q], t)) < 0.018, "Time-dependent boundary or X diffusion");
	}
}

void TestGaussian(const PDESolver& solver, PDESolver::Method method)
{
	const auto slice = solver.MakeSlice(13, 0);
	PDESolver::HeatOptions options{0.1, 0.2, 5};
	options.sampling.method = method;
	const auto exact = [&](const Vector3d& p, double t) {
		const double variance = 0.04 + 2 * options.diffusivity * t;
		return std::pow(0.04 / variance, 1.5) * std::exp(-glm::dot(p, p) / (2 * variance));
	};
	const PDESolver::HeatProblem problem{[&](const Vector3d& p) { return exact(p, 0); }, exact};
	const auto error = [&](const PDESolver::HeatResult& heat) {
		double sum = 0;
		for (size_t q = 0; q < slice.points.size(); ++q)
		{
			const double value = heat.frames.back().values.at(q);
			Check(value >= 0 && value <= 1, "Heat maximum principle");
			const double difference = value - exact(slice.points[q], options.duration);
			sum += difference * difference;
		}
		return std::sqrt(sum / slice.points.size());
	};

	options.sampling.walks = 16;
	const auto few = solver.SolveHeat(problem, slice, options);
	const double coarse = error(few);
	if (method != PDESolver::WALK_ON_SPHERES)
	{
		const auto& last = few.frames.back();
		Check(last.probes > 0 && last.probes < slice.points.size(), "Missing shared heat probes");
		Check(last.paths == last.probes * options.sampling.walks, "Launch budget must be per probe");
		Check(last.reused > 0 && last.startsOnly.size() == slice.points.size() && last.startsOnly != last.values,
		      "Intermediate exits did not contribute");
		Check(few.frames.front().startsOnly == few.frames.front().values, "Time zero changed under reuse");
	}
	// Display times are observations of the same paths. More frames and a
	// different worker count must preserve every common time exactly.
	options.frames = 9;
	options.workers = 3;
	const auto more = solver.SolveHeat(problem, slice.points, options);
	Check(few.steps == more.steps && few.steps >= few.frames.back().paths, "Path reuse across frames");
	for (size_t i = 0; i < few.frames.size(); ++i)
	{
		const auto& reference = few.frames[i];
		const auto& repeat = more.frames[2 * i];
		Check(reference.values == repeat.values && reference.startsOnly == repeat.startsOnly &&
		      reference.reused == repeat.reused, "Frame count or workers changed the estimate");
	}

	options.sampling.seed += 1;
	const auto other = solver.SolveHeat(problem, slice, options);
	Check(more.frames.back().values != other.frames.back().values, "Heat walks ignored the seed");
	options.sampling.seed -= 1;
	options.sampling.walks = 512;
	const double fine = error(solver.SolveHeat(problem, slice, options));
	Check(fine < 0.5 * coarse && fine < 0.008, "Gaussian error did not decrease with the walk count");
	std::cout << (method == PDESolver::SPACE_TIME_WALK_ON_PROBES ? "ST-WoP" :
	              method == PDESolver::WALK_ON_PROBES ? "WoP" : "WoS")
	          << " Gaussian heat RMSE at 16 and 512 walks: " << coarse << ", " << fine << '\n';
}

void TestConstantProbes(const PDESolver& solver)
{
	const PDESolver::HeatProblem constant{[](const Vector3d&) { return 1.0; },
	                                      [](const Vector3d&, double) { return 1.0; }};
	PDESolver::HeatOptions options{0.2, 0.6, 4, {PDESolver::WALK_ON_PROBES, 8}};
	const auto heat = solver.SolveHeat(constant, solver.MakeSlice(12, 0), options);
	for (const auto& frame : heat.frames)
		for (size_t q = 0; q < frame.values.size(); ++q)
			Check(frame.values[q] == 1 && frame.startsOnly.at(q) == 1, "Probe normalization changed a constant");
	const std::vector<Vector3d> shell{{0.9999, 0, 0}};
	const auto projected = solver.SolveHeat(constant, shell, options);
	const auto& last = projected.frames.back();
	Check(last.paths == 0 && last.probes == 0 && last.values.at(0) == 1 && last.startsOnly == last.values,
	      "Shell-only solve should require no probes");
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass the cube fixture");
	SceneObject object(Vector3f(0), Vector3f(0), 1);
	object.CreatePrimitivesFromMesh(argv[1], true);
	const PDESolver solver(object);
	TestHeatSampler();
	TestConstantProbes(solver);
	for (auto method : {PDESolver::WALK_ON_SPHERES, PDESolver::WALK_ON_PROBES, PDESolver::SPACE_TIME_WALK_ON_PROBES})
	{
		TestBoundary(solver, method);
		TestGaussian(solver, method);
	}
	return 0;
}
catch (const std::exception& error)
{
	std::cerr << error.what() << '\n';
	return 1;
}
