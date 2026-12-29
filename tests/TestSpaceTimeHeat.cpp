#include "HeatPulse.h"
#include <limits>
#include <stdexcept>

namespace
{
using Solver = SpaceTimeHeat;
using Profile = HeatPulse::Profile;

void Check(bool valid, const char* message)
{
	if (!valid)
		throw std::runtime_error(message);
}

template <class Function>
void Invalid(Function f)
{
	try { f(); }
	catch (const std::invalid_argument&) { return; }
	throw std::runtime_error("Invalid input was accepted");
}

void TestInputs(const PDESolver& solver)
{
	const double nan = std::numeric_limits<double>::quiet_NaN();
	Invalid([&] { Solver(solver, {{0, 0, 1.1}}, {}); });
	Invalid([&] { Solver(solver, {{nan, 0, 0}}, {}); });
	Invalid([&] { Solver(solver, {}, {0}); });
	Invalid([&] { Solver(solver, {}, {1, nan}); });
	Invalid([&] { Solver(solver, {}, {1, 0.001, 7, 0}); });
	const Solver empty(solver, {}, {});
	Check(empty.Evaluate({}, {0, 1}, 1).frames.back().values.empty(), "Empty domain queries");
	const Solver coincident(solver, {{0, 0, 0}, {0, 0, std::numeric_limits<double>::denorm_min()}}, {1});
	Check(coincident.GetStats().probes == 1, "Nearly coincident points split or overflowed a bin");
	Invalid([&] { empty.Evaluate({}, {}, 1); });
	Invalid([&] { empty.Evaluate({}, {1, 0}, 1); });
	Invalid([&] { empty.Evaluate({}, {nan}, 1); });
	Invalid([&] { empty.Evaluate({}, {-0.1}, 1); });
	Invalid([&] { empty.Evaluate({}, {1}, 0); });
	Invalid([&] { empty.Evaluate({nan, {}}, {1}, 1); });
	Invalid([&] { empty.Evaluate({0, {{2, {}}}}, {1}, 1); });
	Invalid([&] { empty.Evaluate({0, {{-1, [](auto) { return 1.; }}}}, {1}, 1); });

	const Solver shell(solver, {{0.9999, 0, 0}}, {});
	Check(shell.GetStats().paths == 0 && shell.GetStats().probes == 0, "Shell-only launches");
	const auto data = shell.Evaluate({3, {{0, [](auto p) { return p.x; }}, {0.5, [](auto) { return -2.; }}}},
	                                 {0, 0.1, 0.5, 0.5, 1}, 0.3, true);
	Check(data.frames[0].values[0] == 3 && data.frames[1].values[0] == 4 && data.frames[2].values[0] == 2 &&
	      data.frames[3].startsOnly[0] == 2 && data.frames[4].values[0] == 2 && data.rate[2][0] == 0,
	      "Initial data or shell projection");
	try
	{
		shell.Evaluate({0, {{0, [nan](auto) { return nan; }}}}, {1}, 1);
		throw std::runtime_error("Nonfinite change was accepted");
	}
	catch (const std::overflow_error&) {}
}

void TestReplay(const PDESolver& solver)
{
	const auto slice = solver.MakeSlice(14, 0);
	const Solver one(solver, slice.points, {48, 0.0005, 42, 1});
	const Solver many(solver, slice.points, {48, 0.0005, 42, 3});
	const auto& stats = one.GetStats();
	Check(stats.probes < slice.points.size() && stats.paths == 48 * stats.probes &&
	      stats.reused > 0 && stats.steps > stats.paths && stats.bytes > 0, "Missing probe sharing");
	Check(stats.reused == many.GetStats().reused && stats.steps == many.GetStats().steps, "Worker-dependent paths");
	const HeatPulse::Schedule step{0, 0};
	const auto problem = step.Integrated(0, 1);
	const auto coarse = one.Evaluate(problem, {0, 0.2, 0.4, 100}, 0.5);
	const auto fine = many.Evaluate(problem, {0, 0.05, 0.1, 0.12, 0.2, 0.4, 50}, 1, true);
	Check(coarse.rate.empty() && coarse.diffusivityDerivative.empty(), "Unrequested derivatives");
	for (size_t i = 0; i < coarse.frames.size(); ++i)
	{
		const auto& f = coarse.frames[i];
		Check(f.values == fine.frames[2 * i].values && f.startsOnly == fine.frames[2 * i].startsOnly,
		      "Threads, derivatives or time grid changed a shared frame");
		for (size_t q = 0; q < f.values.size(); ++q)
		{
			Check(f.values[q] >= 0 && f.values[q] <= 1 + 1e-13, "Step violated maximum principle");
			if (i)
				Check(f.values[q] >= coarse.frames[i - 1].values[q] - 1e-13, "Decreasing step response");
			else
				Check(f.values[q] == 0, "Incorrect initial value");
			if (i + 1 == coarse.frames.size())
				Check(f.values[q] == 1, "Long-time limit");
		}
	}
	Check(coarse.frames[1].values != coarse.frames[1].startsOnly, "Reuse was ignored");
	const auto raw = one.Evaluate(problem, {0.2}, 0.5, false, Solver::Normalization::Count);
	Check(raw.frames[0].values != coarse.frames[1].values, "Missing count normalization");
	const auto base = one.Evaluate({1.25, {}}, {0, 1, 2}, 1);
	for (const auto& f : base.frames)
		for (double value : f.values)
			Check(value == 1.25, "Constant data changed");
	const Solver independent(solver, slice.points, {12, 0.0005, 87, 2, false});
	const auto plain = independent.Evaluate(problem, {0.2}, 0.5);
	Check(independent.GetStats().reused == 0 && plain.frames[0].values == plain.frames[0].startsOnly,
	      "Disabling reuse retained intermediate exits");
}

void TestUniformBaselines(const PDESolver& solver)
{
	const auto slice = solver.MakeSlice(10, 0);
	const auto boundary = [](const Vector3d& p, double t) { return t > 0.1 ? p.z : -0.25; };
	const PDESolver::HeatProblem fast{PDESolver::HeatProblem::Uniform{0.75}, boundary};
	const PDESolver::HeatProblem original{[](const Vector3d&) { return 0.75; }, boundary};
	for (auto method : {PDESolver::WALK_ON_PROBES, PDESolver::WALK_ON_SPHERES})
	{
		const PDESolver::HeatOptions options{0.4, 0.8, 7, {method, 8}, 2};
		const auto a = solver.SolveHeat(fast, slice, options);
		const auto b = solver.SolveHeat(original, slice, options);
		Check(a.steps == b.steps, "Uniform initial data changed baseline walk counts");
		for (size_t i = 0; i < a.frames.size(); ++i)
			Check(a.frames[i].values == b.frames[i].values && a.frames[i].startsOnly == b.frames[i].startsOnly,
			      "Uniform shortcut changed the sampled solution");
	}
}

void TestLifetime(const char* file)
{
	auto make = [&] {
		SceneObject mesh(Vector3f(0), Vector3f(0), 1);
		mesh.CreatePrimitivesFromMesh(file, true);
		const PDESolver solver(mesh);
		return Solver(solver, {{0, 0, 0}, {0.2, 0, 0}, {1, 0, 0}}, {32, 0.001, 13, 2});
	};
	const auto cache = make();
	// Both the query array and the mesh have gone out of scope. Edits to
	// the boundary still require just one amplitude per path and shell point.
	uint64_t calls = 0;
	const Solver::Problem problem{1, {{0, [&](const Vector3d&) { ++calls; return 2.; }},
	                                  {0.6, [](const Vector3d&) { return -1.; }}}};
	const auto values = cache.Evaluate(problem, {0.1, 0.2, 100}, 1);
	Check(calls == cache.GetStats().paths + 1, "Replayed boundary work grew with the frame count");
	for (double v : values.frames.back().values)
		Check(std::abs(v - 2) < 1e-12, "Cache lifetime or signed boundary change");
}

void TestDerivatives(const PDESolver& solver)
{
	const std::vector<Vector3d> points{{0, 0, 0}, {0, 0.41, 0.26}, {0, -0.24, 0.1}, {0.2, 0.71, 0.4}};
	const Solver cache(solver, points, {512, 0.0002, 47, 2});
	const auto pulse = HeatPulse::Schedule{0.01, 0.22, Profile::Ramp}.Integrated(0, 1);
	const double t = 0.46, k = 0.52, h = 1e-6;
	const auto f = cache.Evaluate(pulse, {t - h, t, t + h}, k, true);
	const auto lo = cache.Evaluate(pulse, {t}, k - h);
	const auto hi = cache.Evaluate(pulse, {t}, k + h);
	auto shifted = pulse;
	for (auto& jump : shifted.jumps)
		jump.time += h;
	const auto later = cache.Evaluate(shifted, {t}, k);
	for (size_t i = 0; i < points.size(); ++i)
	{
		const double dt = (f.frames[2].values[i] - f.frames[0].values[i]) / (2 * h);
		const double dk = (hi.frames[0].values[i] - lo.frames[0].values[i]) / (2 * h);
		Check(std::abs(dt - f.rate[1][i]) < 1e-6 && std::abs(dk - f.diffusivityDerivative[1][i]) < 1e-6,
		      "Pulse derivatives disagree with common-random-number differences");
		Check(std::abs(later.frames[0].values[i] - f.frames[0].values[i]) < 1e-12, "Pulse translation");
	}
}

void TestCubeSensitivity(const PDESolver& solver)
{
	const std::vector<Vector3d> points{{0, 0, 0}, {0.18, 0.27, 0.34}, {-0.2, 0.35, -0.32}};
	const Solver cache(solver, points, {16384, 0.0001, 113, 3});
	const HeatPulse::Schedule pulse{0.03, 0.29, Profile::Ramp};
	const std::vector<double> times{0.23, 0.45, 0.62, 0.96};
	const double k = 0.6, h = 1e-5;
	const auto response = cache.Evaluate(pulse.Integrated(0, 1), times, k, true);
	double rate = 0, diffusion = 0;
	for (size_t f = 0; f < times.size(); ++f)
		for (size_t q = 0; q < points.size(); ++q)
		{
			const double t = times[f];
			const auto& p = points[q];
			const double dt = (pulse.Cube(p, t + h, k) - pulse.Cube(p, t - h, k)) / (2 * h);
			const double dk = (pulse.Cube(p, t, k + h) - pulse.Cube(p, t, k - h)) / (2 * h);
			rate = std::max(rate, std::abs(dt - response.rate[f][q]));
			diffusion = std::max(diffusion, std::abs(dk - response.diffusivityDerivative[f][q]));
		}
	std::cout << "Cube maximum sensitivity error " << rate << " (time), " << diffusion << " (diffusivity)\n";
	Check(rate < 0.06 && diffusion < 0.04, "Temperature sensitivities disagree with the cube reference");
}

double Error(const Solver& cache, const PDESlice& slice, const HeatPulse::Schedule& pulse)
{
	const std::vector<double> times{0.025, 0.073, 0.12, 0.24, 0.37, 0.5, 0.8, 1.5};
	const double k = 0.5;
	const auto data = cache.Evaluate(pulse.Integrated(0, 1), times, k);
	double sum = 0;
	for (size_t f = 0; f < times.size(); ++f)
		for (size_t i = 0; i < slice.points.size(); ++i)
		{
			const double estimate = data.frames[f].values[i];
			Check(estimate >= -1e-12 && estimate <= 1 + 1e-12, "Pulse out of range");
			const double error = estimate - pulse.Cube(slice.points[i], times[f], k);
			sum += error * error;
		}
	return std::sqrt(sum / (times.size() * slice.points.size()));
}

void TestConvergence(const PDESolver& solver)
{
	const auto slice = solver.MakeSlice(16, 0.23);
	const Solver coarse(solver, slice.points, {16, 0.0002, 7, 2});
	const Solver fine(solver, slice.points, {512, 0.0002, 7, 3});
	for (HeatPulse::Schedule schedule : {HeatPulse::Schedule{0, 0}, {0.025, 0.24, Profile::Ramp}})
	{
		const double low = Error(coarse, slice, schedule), high = Error(fine, slice, schedule);
		std::cout << "Cube space-time RMSE at 16 and 512 launches " << low << ", " << high << '\n';
		Check(high < 0.45 * low && high < 0.015, "Cube step or ramp pulse failed to converge");
	}
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 2, "Pass the cube fixture");
	SceneObject object(Vector3f(0), Vector3f(0), 1);
	object.CreatePrimitivesFromMesh(argv[1], true);
	const PDESolver solver(object);
	TestInputs(solver);
	TestReplay(solver);
	TestUniformBaselines(solver);
	TestLifetime(argv[1]);
	TestDerivatives(solver);
	TestCubeSensitivity(solver);
	TestConvergence(solver);
}
catch (const std::exception& error)
{
	std::cerr << error.what() << '\n';
	return 1;
}
