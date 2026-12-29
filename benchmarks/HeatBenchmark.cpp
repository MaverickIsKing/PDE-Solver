#include "ClockVariance.h"
#include "HeatBall.h"
#include "HeatPulse.h"
#include <charconv>
#include <chrono>
#include <filesystem>
#include <iomanip>
#include <stdexcept>
#include <string_view>

// Reproducible whole-field comparison. Timings exclude mesh loading,
// reference generation and error computation. CSV on stdout, setup on stderr.
namespace
{
using Frames = std::vector<PDESolver::Result>;
using Clock = std::chrono::steady_clock;
using Fields = std::vector<std::vector<double>>;

double Seconds(Clock::time_point start)
{
	return std::chrono::duration<double>(Clock::now() - start).count();
}

int Number(std::string_view text, int maximum)
{
	int n = 0;
	const auto last = text.data() + text.size();
	const auto parsed = std::from_chars(text.data(), last, n);
	if (parsed.ptr != last || parsed.ec != std::errc{} || n < 1 || n > maximum)
		throw std::invalid_argument("Benchmark count outside the supported range.");
	return n;
}

Fields Reference(const PDESolver& solver, const PDESlice& slice, const HeatPulse::Schedule& pulse,
                 const PDESolver::HeatProblem& sampled, const std::vector<double>& times,
                 PDESolver::HeatOptions options, bool cube)
{
	Fields reference(times.size(), std::vector<double>(slice.points.size()));
	if (cube)
	{
		for (size_t f = 1; f < times.size(); ++f)
			for (size_t q = 0; q < slice.points.size(); ++q)
				reference[f][q] = pulse.Cube(slice.points[q], times[f], options.diffusivity);
		return reference;
	}

	// A separate pair of high-budget WoS estimates provides an estimate
	// of reference noise. Keep the same epsilon as the tested methods.
	options.sampling.walks = 1024;
	options.sampling.seed = 1000001;
	const auto a = solver.SolveHeat(sampled, slice, options);
	++options.sampling.seed;
	const auto b = solver.SolveHeat(sampled, slice, options);
	double noise = 0;
	for (size_t f = 1; f < times.size(); ++f)
		for (size_t q = 0; q < slice.points.size(); ++q)
		{
			const double x = a.frames[f].values[q], y = b.frames[f].values[q];
			reference[f][q] = (x + y) * 0.5;
			noise += (x - y) * (x - y) * 0.25;
		}
	std::cerr << "Spot reference uses 2048 independent WoS walks per query, estimated RMS noise "
	          << std::sqrt(noise / ((times.size() - 1) * slice.points.size())) << '\n';
	return reference;
}

double Error(const Frames& result, const Fields& reference, bool starts)
{
	double error = 0;
	for (size_t i = 1; i < result.size(); ++i)
	{
		const auto& field = starts ? result[i].startsOnly : result[i].values;
		for (size_t j = 0; j < field.size(); ++j)
		{
			const double e = field[j] - reference[i][j];
			error += e * e;
		}
	}
	return std::sqrt(error / ((result.size() - 1) * reference[0].size()));
}
} // namespace

int main(int argc, char** argv)
try
{
	if (argc != 8)
		throw std::invalid_argument("Usage: HeatBenchmark cube|spot step|pulse size walks frames seeds threads");
	const std::string_view mesh(argv[1]), kind(argv[2]);
	if ((mesh != "cube" && mesh != "spot") || (kind != "step" && kind != "pulse"))
		throw std::invalid_argument("Choose cube or spot and step or pulse.");
	const bool cube = mesh == "cube";
	const int size = Number(argv[3], 160), walks = Number(argv[4], 65536);
	const int frames = Number(argv[5], 241), seeds = Number(argv[6], 10000);
	const unsigned workers = Number(argv[7], 256);
	if (size < 8 || frames < 2)
		throw std::invalid_argument("Use at least 8 pixels and 2 frames.");

	const std::filesystem::path meshes = PDE_MESH_DIR;
	SceneObject object(Vector3f(0), Vector3f(0), 1);
	object.CreatePrimitivesFromMesh((meshes / (cube ? "cube.obj" : "spot_smooth.obj")).string(), true);
	const PDESolver solver(object);
	const auto bounds = solver.GetBVH().GetBounds();
	const Vector3d extent = Vector3d(bounds.max) - Vector3d(bounds.min);
	const Vector3d center = Vector3d(bounds.min) + 0.5 * extent;
	const double length = 0.5 * std::max({extent.x, extent.y, extent.z});
	const auto slice = solver.MakeSlice(size, center.x);
	PDESolver::HeatOptions options{0.5 * length * length, 0.4, frames, {PDESolver::WALK_ON_SPHERES, walks}, workers};
	const HeatPulse::Schedule pulse = kind == "step" ? HeatPulse::Schedule{0, 0} :
	                                  HeatPulse::Schedule{0.02, 0.14, HeatPulse::Profile::Ramp};
	const auto sampled = pulse.Sampled(center.z, length);
	const auto integrated = pulse.Integrated(center.z, length);
	std::vector<double> times(frames);
	for (int i = 0; i < frames; ++i)
		times[i] = options.duration * (double(i) / (frames - 1));
	const auto reference = Reference(solver, slice, pulse, sampled, times, options, cube);

	const auto start = Clock::now();
	const auto check = HeatBall::Law(0, 1).Evaluate(0.1);
	if (!(check.cdf > 0 && check.cdf < 1))
		throw std::runtime_error("Kernel initialization failed.");
	std::cerr << "Shared table built in " << Seconds(start) << " s, " << HeatBall::Law::TableBytes() << " bytes\n";
	std::cout << "mesh,case,size,queries,walks,frames,threads,seed,method,seconds,trace_s,replay_s,rmse,"
	             "starts_rmse,paths,reused,steps,cache_bytes,clock_variance\n" << std::setprecision(9);

	for (int seed = 1; seed <= seeds; ++seed)
	{
		options.sampling.seed = seed;
		const SpaceTimeHeat::Settings settings{walks, options.sampling.epsilon, options.sampling.seed, workers};
		for (int i = 0; i < 3; ++i)
		{
			// Rotate method order to avoid always timing the same one first.
			const int method = (seed - 1 + i) % 3;
			const auto begin = Clock::now();
			Frames result;
			uint64_t steps;
			size_t bytes = 0;
			double trace = 0, replay = 0, seconds;
			if (method == 2)
			{
				const SpaceTimeHeat cache(solver, slice.points, settings);
				trace = Seconds(begin);
				result = cache.Evaluate(integrated, times, options.diffusivity).frames;
				seconds = Seconds(begin);
				replay = seconds - trace;
				bytes = cache.GetStats().bytes;
				steps = cache.GetStats().steps;
			}
			else
			{
				options.sampling.method = method == 0 ? PDESolver::WALK_ON_SPHERES : PDESolver::WALK_ON_PROBES;
				auto solve = solver.SolveHeat(sampled, slice, options);
				seconds = Seconds(begin);
				steps = solve.steps;
				result = std::move(solve.frames);
			}
			const char* name = method == 0 ? "wos" : method == 1 ? "wop" : "stwop";
			std::cout << mesh << ',' << kind << ',' << size << ',' << slice.points.size() << ',' << walks << ','
			          << frames << ',' << workers << ',' << seed << ',' << name << ',' << seconds << ',';
			if (method == 2)
				std::cout << trace << ',' << replay;
			else
				std::cout << ',';
			std::cout << ',' << Error(result, reference, false) << ',';
			if (method != 0)
				std::cout << Error(result, reference, true);
			std::cout << ',' << result.back().paths << ',' << result.back().reused << ',' << steps << ',' << bytes << ',';
			if (method == 2)
			{
				// Rebuild from the same seed outside the timed region. This
				// independently checks replay against the conditional mean.
				const auto cache = HeatPaths::Build(solver, slice.points, settings);
				std::cout << ClockVariance(*cache, integrated, times, options.diffusivity, result);
			}
			std::cout << std::endl;
		}
	}
}
catch (const std::exception& error)
{
	std::cerr << error.what() << '\n';
	return 1;
}
