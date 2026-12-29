#include "HeatGaussian.h"
#include "HeatPulse.h"
#include "SpaceTimeHeat.h"
#include <atomic>
#include <limits>
#include <stdexcept>

namespace
{
using Cache = SpaceTimeHeat;
using Problem = PDESolver::HeatProblem;
constexpr auto INTERIOR = Cache::Storage::Interior;

void Check(bool valid, const char* message)
{
	if (!valid)
		throw std::runtime_error(message);
}

template <class Error, class F>
void Expect(F f)
{
	try { f(); }
	catch (const Error&) { return; }
	throw std::runtime_error("Expected field replay to reject invalid input");
}

double Extent(const Vector3d& p) { return std::max({std::abs(p.x), std::abs(p.y), std::abs(p.z)}); }

// With zero boundary temperature a Dirichlet eigenfunction decays at a
// known rate. Both the first probe and the subsequent spheres matter.
double Initial(const Vector3d& p)
{
	Check(Extent(p) <= 1 + 1e-12, "Initial data requested outside the domain");
	const double k = glm::half_pi<double>();
	return std::cos(k * p.x) * std::cos(k * p.y) * std::cos(k * p.z);
}

void TestCooling(const PDESolver& solver)
{
	const auto slice = solver.MakeSlice(14, 0.13);
	const double kappa = 0.4;
	const std::vector<double> times{0., 0.002, 0.06, 0.21, 0.46, 0.85, 1.5};
	std::atomic<unsigned> hits{0};
	const Problem field{Initial, [&](const Vector3d& p, double t) {
		Check(std::abs(Extent(p) - 1) < 1e-10 && t >= 0 && t <= times.back(), "Invalid boundary evaluation");
		++hits;
		return 0.;
	}};
	auto error = [&](int walks) {
		const Cache cache(solver, slice.points, {walks, 0.0002, 232, 3}, INTERIOR);
		const auto result = cache.EvaluateField(field, times, kappa);
		const auto& stats = cache.GetStats();
		Check(stats.reused > 0 && stats.paths == stats.probes * walks && result.steps >= stats.steps,
		      "Missing field path reuse");
		double sum = 0;
		for (size_t f = 0; f < times.size(); ++f)
			for (size_t q = 0; q < slice.points.size(); ++q)
			{
				const auto& frame = result.frames[f];
				const double value = frame.values[q];
				Check(value >= 0 && value <= 1 && frame.startsOnly[q] >= 0 && frame.startsOnly[q] <= 1,
				      "Zero-wall cooling violated the maximum principle");
				const double initial = Initial(slice.points[q]);
				if (f == 0)
					Check(value == initial && frame.paths == 0, "Time-zero data changed");
				const double k = glm::half_pi<double>();
				const double e = value - initial * std::exp(-3 * k * k * kappa * times[f]);
				sum += e * e;
			}
		return std::sqrt(sum / (slice.points.size() * (times.size() - 1)));
	};
	const double coarse = error(8), fine = error(384);
	std::cout << "Zero-boundary cooling RMSE at 8 and 384 walks " << coarse << ", " << fine << '\n';
	Check(hits > 0 && fine < 0.012 && fine < 0.45 * coarse, "Nonuniform field failed to converge");
}

void TestReplay(const PDESolver& solver)
{
	const auto slice = solver.MakeSlice(12, 0);
	const Cache cache(solver, slice.points, {24, 0.0005, 21, 2}, INTERIOR);
	HeatGaussian example(solver, slice, 0.1);
	const auto shortRun = cache.EvaluateField(example.Data(), {0, 0.02, 0.1}, example.Diffusivity());
	example.SetDiffusivity(0.2);
	const auto replay = cache.EvaluateField(example.Data(), {0.01, 0.05, 0.05, 0.6}, example.Diffusivity());
	for (size_t i = 0; i < 2; ++i)
	{
		Check(shortRun.frames[i + 1].values == replay.frames[i].values &&
		      shortRun.frames[i + 1].startsOnly == replay.frames[i].startsOnly, "Clock scaling or horizon changed replay");
	}
	Check(replay.frames[1].values == replay.frames[2].values, "Repeated time changed a field");
	// A uniform shift of both callbacks must shift the reconstructed
	// field, including paths reused from noncentral entries.
	const auto data = example.Data();
	const Problem shifted{[&](const Vector3d& p) { return data.initial(p) - 1.25; },
	                      [&](const Vector3d& p, double t) { return data.boundary(p, t) - 1.25; }};
	const auto changed = cache.EvaluateField(shifted, {0.05}, example.Diffusivity());
	for (size_t q = 0; q < slice.points.size(); ++q)
	{
		Check(std::abs(changed.frames[0].values[q] - replay.frames[1].values[q] + 1.25) < 1e-12 &&
		      std::abs(changed.frames[0].startsOnly[q] - replay.frames[1].startsOnly[q] + 1.25) < 1e-12,
		      "Changing temperature units changed the weighting");
	}
	const Problem constant{[](const Vector3d&) { return -2.; }, [](const Vector3d&, double) { return -2.; }};
	for (int n : {1, 8})
	{
		const Cache minimal(solver, slice.points, {n, 0.001, 9, 2, false}, INTERIOR);
		const auto sequence = minimal.EvaluateField(constant, {0, 1e-8, 0.02, 0.1, 0.3, 0.9, 20}, 1);
		for (const auto& frame : sequence.frames)
		{
			Check(frame.reused == 0 && frame.values == frame.startsOnly, "Unexpected reuse");
			for (double value : frame.values)
				Check(value == -2, "Constant temperature changed during field replay");
		}
	}
}

// A signed half-space step evolves to an error function. Reorient the
// discontinuity without rebuilding the mesh cache, including points on
// the jump and on either side of the first probe's coverage threshold.
void TestDiscontinuity(const PDESolver& solver)
{
	std::vector<Vector3d> points{{0, 0, 0}};
	for (double x : {-0.94, -0.6, -0.59, -0.3, -0.03, 0.003, 0.06, 0.58, 0.61, 0.9})
	{
		points.push_back({x, 0, 0});
		points.push_back({0, x, 0});
	}
	const Cache cache(solver, points, {2048, 0.0001, 67, 3}, INTERIOR);
	const std::vector<double> times{0, 1e-6, 0.002, 0.07, 0.16, 0.5, 1.5};
	double sum = 0, worst = 0;
	for (int axis : {0, 1})
	{
		const auto sign = [axis](const Vector3d& p) {
			Check(Extent(p) <= 1 + 1e-12, "Initial discontinuity sampled outside the domain");
			return p[axis] > 0 ? 1. : p[axis] < 0 ? -1. : 0.;
		};
		const auto exact = [axis, sign](const Vector3d& p, double t) {
			return t == 0 ? sign(p) : std::erf(p[axis] / (2 * std::sqrt(t)));
		};
		const auto response = cache.EvaluateField({sign, exact}, times, 1);
		for (size_t f = 0; f < times.size(); ++f)
			for (size_t q = 0; q < points.size(); ++q)
			{
				const double value = response.frames[f].values[q];
				const double error = std::abs(value - exact(points[q], times[f]));
				Check(std::abs(value) <= 1 + 1e-14 && (f != 0 || error == 0), "Invalid signed solution");
				sum += error * error;
				worst = std::max(worst, error);
			}
	}
	const double rmse = std::sqrt(sum / (2 * (times.size() - 1) * points.size()));
	std::cout << "Discontinuous field RMSE " << rmse << " | max error " << worst << '\n';
	Check(rmse < 0.025 && worst < 0.09, "Incorrect diffusion across a jump");
}

void TestInputs(const PDESolver& solver)
{
	const Problem valid{Initial, [](const Vector3d&, double t) { return 1 + t; }};
	const Cache compact(solver, {{0, 0, 0}}, {1});
	Expect<std::logic_error>([&] { compact.EvaluateField(valid, {1}, 1); });
	const Cache empty(solver, {}, {}, INTERIOR);
	Check(empty.EvaluateField(valid, {0, 1}, 1).frames[1].values.empty(), "Expected empty field");
	const Cache shell(solver, {{0.9999, 0, 0}}, {}, INTERIOR);
	const auto data = shell.EvaluateField(valid, {0, 0.1, 1.2}, 1);
	Check(shell.GetStats().paths == 0 && data.frames[0].values[0] == Initial({0.9999, 0, 0}) &&
	      data.frames.back().values[0] == 2.2, "Incorrect shell projection");
	Expect<std::invalid_argument>([&] { shell.EvaluateField({}, {1}, 1); });
	Expect<std::invalid_argument>([&] { shell.EvaluateField(valid, {}, 1); });
	Expect<std::invalid_argument>([&] { shell.EvaluateField(valid, {1, 0}, 1); });
	Expect<std::invalid_argument>([&] { shell.EvaluateField(valid, {1}, -1); });
	Expect<std::invalid_argument>([&] { shell.EvaluateField(valid, {2}, std::numeric_limits<double>::max()); });
	const auto slice = solver.MakeSlice(8, 0);
	const Cache cache(solver, slice.points, {2, 0.0005, 1, 3}, INTERIOR);
	Expect<std::runtime_error>([&] {
		cache.EvaluateField({[](const Vector3d&) { return std::numeric_limits<double>::quiet_NaN(); }, valid.boundary},
		                    {0.0001}, 1);
	});
	Expect<std::runtime_error>([&] {
		cache.EvaluateField({Initial, [](const Vector3d&, double) { return std::numeric_limits<double>::infinity(); }},
		                    {1e6}, 1);
	});
	Expect<std::invalid_argument>([&] {
		solver.Solve({Initial}, slice.points, {PDESolver::SPACE_TIME_WALK_ON_PROBES, 8});
	});
}

// Uniform initial data is the overlap with case 8. Check both replay
// interfaces on one interior cache against the separable cube response.
void TestPulse(const PDESolver& solver)
{
	const HeatPulse::Schedule pulse{0.02, 0.35, HeatPulse::Profile::Ramp};
	const std::vector<Vector3d> points{{0, 0, 0}, {0.1, 0, 0.53}, {0, 0, -0.59},
	                                   {0, 0, 0.71}, {-0.9, 0.15, 0.27}};
	const Cache cache(solver, points, {2048, 0.0001, 234, 3}, INTERIOR);
	const std::vector<double> times{0., 0.02, 0.15, 0.35, 0.41, 0.8};
	const auto sampled = cache.EvaluateField(pulse.Sampled(0, 1), times, 0.6);
	const auto integrated = cache.Evaluate(pulse.Integrated(0, 1), times, 0.6);
	for (size_t f = 0; f < times.size(); ++f)
		for (size_t q = 0; q < points.size(); ++q)
		{
			const double exact = pulse.Cube(points[q], times[f], 0.6);
			for (const auto* frame : {&sampled.frames[f], &integrated.frames[f]})
				for (double value : {frame->values[q], frame->startsOnly[q]})
					Check(value >= 0 && value <= 1 && std::abs(value - exact) < 0.045,
					      "Interior cache changed a boundary pulse");
		}
}

void TestLifetime(const char* mesh)
{
	auto trace = [&] {
		SceneObject cube(Vector3f(0), Vector3f(0), 1);
		cube.CreatePrimitivesFromMesh(mesh, true);
		const PDESolver solver(cube);
		return Cache(solver, {{0, 0, 0}, {0.59, 0, 0}, {0.8, 0, 0}}, {64, 0.001, 8, 2}, INTERIOR);
	};
	const auto cache = trace();
	const auto response = cache.EvaluateField({Initial, [](const Vector3d&, double) { return 0.; }}, {0.05, 10}, 1);
	Check(response.frames.front().values[0] > 0.5 && response.frames.back().values[0] == 0,
	      "Field cache depends on the original scene lifetime");
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass the cube fixture");
	SceneObject cube(Vector3f(0), Vector3f(0), 1);
	cube.CreatePrimitivesFromMesh(argv[1], true);
	const PDESolver solver(cube);
	TestInputs(solver);
	TestLifetime(argv[1]);
	TestReplay(solver);
	TestCooling(solver);
	TestDiscontinuity(solver);
	TestPulse(solver);
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}
