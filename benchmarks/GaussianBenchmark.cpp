#include "HeatBall.h"
#include "HeatGaussian.h"
#include "HeatRadius.h"
#include "SpaceTimeHeat.h"
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace
{
using Clock = std::chrono::steady_clock;
using Reference = std::vector<std::vector<double>>;

double Seconds(Clock::time_point start)
{
	return std::chrono::duration<double>(Clock::now() - start).count();
}

int Number(std::string_view text, int low, int high)
{
	int n;
	const auto end = text.data() + text.size();
	const auto parsed = std::from_chars(text.data(), end, n);
	if (parsed.ptr != end || parsed.ec != std::errc{} || n < low || n > high)
		throw std::invalid_argument("Invalid Gaussian benchmark count.");
	return n;
}

struct Errors
{
	double rmse, final, starts;
};

Errors Compare(const PDESolver::HeatResult& result, const Reference& exact)
{
	double error = 0, last = 0, starts = 0;
	const auto count = exact[0].size();
	for (size_t f = 1; f < exact.size(); ++f)
	{
		const auto& frame = result.frames.at(f);
		for (size_t q = 0; q < count; ++q)
		{
			const double e = frame.values.at(q) - exact[f][q];
			if (!std::isfinite(e))
				throw std::runtime_error("Non-finite Gaussian error.");
			error += e * e;
			if (f + 1 == exact.size())
				last += e * e;
			if (!frame.startsOnly.empty())
			{
				const double d = frame.startsOnly.at(q) - exact[f][q];
				if (!std::isfinite(d))
					throw std::runtime_error("Non-finite launch-only Gaussian error.");
				starts += d * d;
			}
		}
	}
	const double samples = double(count) * (exact.size() - 1);
	return {std::sqrt(error / samples), std::sqrt(last / count), std::sqrt(starts / samples)};
}
} // namespace

int main(int argc, char** argv)
try
{
	if (argc != 10)
		throw std::invalid_argument("Usage: GaussianBenchmark cube|spot size frames first_seed seeds workers wos wop stwop");
	const std::string_view mesh(argv[1]);
	if (mesh != "cube" && mesh != "spot")
		throw std::invalid_argument("Choose cube or spot.");
	const int size = Number(argv[2], 8, 160), frames = Number(argv[3], 2, 241);
	const int first = Number(argv[4], 0, 1000000), seeds = Number(argv[5], 1, 10000);
	const unsigned workers = Number(argv[6], 1, 256);
	const int walks[] = {Number(argv[7], 0, 65536), Number(argv[8], 0, 65536), Number(argv[9], 0, 65536)};
	if (!walks[0] && !walks[1] && !walks[2])
		throw std::invalid_argument("Set at least one positive walk count.");

	const std::filesystem::path meshes = PDE_MESH_DIR;
	SceneObject object(Vector3f(0), Vector3f(0), 1);
	object.CreatePrimitivesFromMesh((meshes / (mesh == "cube" ? "cube.obj" : "spot_smooth.obj")).string(), true);
	const PDESolver solver(object);
	const auto bounds = solver.GetBVH().GetBounds();
	const auto slice = solver.MakeSlice(size, (double(bounds.min.x) + bounds.max.x) * 0.5);
	const HeatGaussian gaussian(solver, slice, 0.1);
	const auto data = gaussian.Data();
	PDESolver::HeatOptions options{gaussian.Diffusivity(), 0.2, frames, {}, workers};
	std::vector<double> times(frames);
	Reference exact(frames);
	for (int f = 0; f < frames; ++f)
	{
		times[f] = options.duration * (double(f) / (frames - 1));
		for (const auto& point : slice.points)
			exact[f].push_back(gaussian.Exact(point, times[f]));
	}

	double setup = 0;
	if (walks[2])
	{
		const auto start = Clock::now();
		if (!(HeatBall::Law(0, 1).Evaluate(0.1).cdf > 0 && HeatBall::SurvivorRadius(0.5).At(0.1) > 0))
			throw std::runtime_error("Heat table initialization failed.");
		setup = Seconds(start);
	}

	std::cout << "mesh,size,queries,frames,threads,seed,method,walks,seconds,setup_s,trace_s,replay_s,"
	             "rmse,final_rmse,starts_rmse,paths,reused,steps,cache_bytes\n" << std::setprecision(10);
	for (int i = 0; i < seeds; ++i)
		for (int j = 0; j < 3; ++j)
		{
			const int method = (i + j) % 3;
			if (walks[method] == 0)
				continue;
			const uint64_t seed = first + i;
			const char* name = method == 0 ? "wos" : method == 1 ? "wop" : "stwop";
			options.sampling.seed = seed;
			options.sampling.walks = walks[method];
			PDESolver::HeatResult result;
			double seconds, trace = 0;
			size_t bytes = 0;
			const auto begin = Clock::now();
			if (method == 2)
			{
				const SpaceTimeHeat cache(solver, slice.points, {walks[2], options.sampling.epsilon, seed, workers},
				                          SpaceTimeHeat::Storage::Interior);
				trace = Seconds(begin);
				result = cache.EvaluateField(data, times, options.diffusivity);
				seconds = Seconds(begin);
				bytes = cache.GetStats().bytes;
			}
			else
			{
				options.sampling.method = method == 0 ? PDESolver::WALK_ON_SPHERES : PDESolver::WALK_ON_PROBES;
				result = solver.SolveHeat(data, slice, options);
				seconds = Seconds(begin);
			}
			const auto error = Compare(result, exact);
			const auto& last = result.frames.back();
			std::cout << mesh << ',' << size << ',' << slice.points.size() << ',' << frames << ',' << workers
			          << ',' << seed << ',' << name << ',' << walks[method] << ',' << seconds << ',';
			if (method == 2)
				std::cout << setup << ',' << trace << ',' << seconds - trace;
			else
				std::cout << ",,";
			std::cout << ',' << error.rmse << ',' << error.final << ',';
			if (method != 0)
				std::cout << error.starts;
			std::cout << ',' << last.paths << ',' << last.reused << ',' << result.steps << ',' << bytes << std::endl;
		}
}
catch (const std::exception& error)
{
	std::cerr << error.what() << '\n';
	return 1;
}
