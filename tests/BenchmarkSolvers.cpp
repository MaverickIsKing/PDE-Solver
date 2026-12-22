#include "GaussianCapture.h"
#include "GaussianGraph.h"
#include "PDEThreads.h"
#include <chrono>
#include <iomanip>
#include <numeric>
#include <fstream>
#include <stdexcept>

namespace
{
using RGB = GaussianGraph::RGB;
using Clock = std::chrono::steady_clock;
using Queries = std::vector<uint32_t>;
constexpr double RATE = 0.35;

double Milliseconds(Clock::time_point start)
{
	return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

RGB Input(const GaussianScene& scene, const GaussianGraph& graph)
{
	RGB values;
	for (const auto& node : graph.GetNodes()) values.emplace_back(scene.splats[node.splat].BaseColor());
	return values;
}

// Independently converged scalar PCG, exercised only outside timed runs.
RGB Reference(const GaussianGraph& graph, const RGB& input, unsigned workers)
{
	RGB result(input.size());
	PDEThreads::Run(3, workers, [&](size_t channel) {
		const auto c = int(channel);
		std::vector<double> values(input.size());
		for (size_t i = 0; i < input.size(); ++i) values[i] = input[i][c];
		const auto solution = graph.ImplicitStep(values, RATE);
		for (size_t i = 0; i < input.size(); ++i) result[i][c] = solution[i];
	});
	return result;
}

// A brush around the bounds center and a sparse survey in k-d tree order.
// Decide the points from geometry alone, before evaluating either solver.
Queries Brush(const GaussianScene& scene, const GaussianGraph& graph, size_t count)
{
	const auto center = scene.GetBounds().center;
	std::vector<std::pair<double, uint32_t>> distance;
	for (const auto& node : graph.GetNodes())
	{
		const auto d = Vector3d(scene.splats[node.splat].center) - center;
		distance.emplace_back(glm::dot(d, d), uint32_t(distance.size()));
	}
	std::partial_sort(distance.begin(), distance.begin() + count, distance.end());
	Queries result;
	for (size_t i = 0; i < count; ++i) result.push_back(distance[i].second);
	return result;
}

Queries Survey(size_t n, size_t count)
{
	Queries result;
	for (size_t i = 0; i < count; ++i)
		result.push_back(uint32_t(((2 * i + 1) * n) / (2 * count)));
	return result;
}

double Error(const RGB& result, const RGB& reference, const Queries& query)
{
	const size_t count = query.empty() ? reference.size() : query.size();
	if (result.size() != count && result.size() != reference.size())
		throw std::runtime_error("Wrong number of RGB results.");
	double total = 0;
	for (size_t i = 0; i < count; ++i)
	{
		const auto row = query.empty() ? i : query[i];
		const auto d = result[result.size() == reference.size() ? row : i] - reference[row];
		total += glm::dot(d, d);
	}
	if (!std::isfinite(total)) throw std::runtime_error("Non-finite solver result.");
	return std::sqrt(total / (3 * count));
}

struct Workload
{
	std::string name;
	Queries query;
	double target;
	int walks, sweeps;
	int steps = -1;
};

struct Record
{
	double ms, error;
	uint64_t paths = 0, reused = 0;
};

double Median(std::vector<double> values)
{
	std::sort(values.begin(), values.end());
	return 0.5 * (values[values.size() / 2] + values[(values.size() - 1) / 2]);
}

void Measure(const std::filesystem::path& models, bool studio, unsigned workers, int trials, std::ostream& csv)
{
	const std::string scene = studio ? "studio" : "plane";
	const auto model = GaussianCapture::LoadModel(models / (scene + ".ply"));
	const auto start = Clock::now();
	const GaussianGraph graph(model.scene, workers, GaussianGraph::Guidance::RESTORATION, model.confidence);
	const double graphMs = Milliseconds(start);
	const auto input = Input(model.scene, graph);
	if (input.size() < 4096) throw std::invalid_argument("Benchmark requires at least 4096 active splats.");
	const auto reference = Reference(graph, input, workers);
	if (Error(graph.ImplicitRGB(input, RATE, workers), reference, {}) > 1e-8)
		throw std::runtime_error("Scalar and packed PCG disagree.");
	std::cout << "\n" << scene << " | " << input.size() << " active splats | shared graph " << graphMs
	          << " ms | " << workers << " CPU workers\n";

	// Freeze the previous 64-walk accuracy ceilings. The tighter test uses
	// the same 0.001 threshold on both scenes. No evaluation pixels enter.
	const double target = studio ? 0.012936 : 0.007618;
	std::vector<Workload> tests{
	    {"full", {}, target, 1, 8},
	    {"walks", {}, target, studio ? 40 : 48, 0},
	    {"tight", {}, 0.001, 1, studio ? 21 : 18},
	    {"survey128", Survey(input.size(), 128), target, 128, 0},
	    {"survey1024", Survey(input.size(), 1024), target, 96, 0},
	    {"survey4096", Survey(input.size(), 4096), target, 96, 0},
	    {"brush128", Brush(model.scene, graph, 128), target, studio ? 128 : 320, 0}
	};

	// Give PCG the smallest iteration budget that passes on precisely the
	// requested rows. Calibration is untimed. Zero means the input suffices.
	for (int k = 0; k <= 64; ++k)
	{
		RGB x = k ? graph.ImplicitRGB(input, RATE, workers, k) : input;
		bool done = true;
		for (auto& test : tests)
			if (test.steps < 0)
			{
				if (Error(x, reference, test.query) <= test.target) test.steps = k;
				else done = false;
			}
		if (done) break;
	}

	for (const auto& test : tests)
	{
		if (test.steps < 0) throw std::runtime_error("No PCG budget met the requested error.");
		const auto count = test.query.empty() ? input.size() : test.query.size();
		const auto inputError = Error(input, reference, test.query);
		const auto pcg = [&]() -> Record {
			if (!test.steps) return {0, inputError};
			const auto begin = Clock::now();
			const auto x = graph.ImplicitRGB(input, RATE, workers, test.steps);
			const double time = Milliseconds(begin);
			return {time, Error(x, reference, test.query)};
		};
		const auto walk = [&](int seed, bool reuse) -> Record {
			const PDESolver::Options sampling{PDESolver::WALK_ON_PROBES, test.walks, 0.0005, uint64_t(seed)};
			const auto begin = Clock::now();
			auto result = test.query.empty() ? graph.SolveEdgeProbes(input, RATE, sampling, workers, reuse) :
			    graph.QueryRGB(input, RATE, sampling, test.query, workers, reuse);
			if (test.sweeps) graph.RefineRGB(input, result.estimate, RATE, test.sweeps, workers);
			const double time = Milliseconds(begin);
			return {time, Error(result.estimate, reference, test.query), result.paths, result.reused};
		};
		const auto deterministic = [&]() -> Record {
			const auto begin = Clock::now();
			RGB x(input);
			graph.RefineRGB(input, x, RATE, test.sweeps, workers);
			const double time = Milliseconds(begin);
			return {time, Error(x, reference, test.query)};
		};

		// One untimed warmup. Alternate which solver goes first. Measure
		// the ablations separately so neither is in the paired timing.
		pcg();
		walk(1, true);
		const auto write = [&](const char* method, int seed, const Record& r) {
			csv << scene << ',' << workers << ',' << test.name << ',' << count << ',' << test.target
			    << ',' << inputError << ',' << seed << ',' << method << ',' << test.steps << ','
			    << test.walks << ',' << test.sweeps << ',' << r.ms << ',' << r.error << ','
			    << int(r.error <= test.target) << ',' << r.paths << ',' << r.reused << ',' << graphMs << '\n';
		};
		std::vector<double> pcgMs, walkMs;
		double worst = 0;
		for (int i = 0; i < trials; ++i)
		{
			const int seed = 1001 + i;
			Record a{}, b{};
			if (i % 2) { b = walk(seed, true); a = pcg(); }
			else { a = pcg(); b = walk(seed, true); }
			write(test.steps ? "pcg" : "input", seed, a);
			write(test.sweeps ? "hybrid" : "wop", seed, b);
			pcgMs.push_back(a.ms);
			walkMs.push_back(b.ms);
			worst = std::max(worst, b.error);
		}
		std::cout << std::setw(12) << test.name << " | " << (test.steps ? "PCG" : "input") << " (" << test.steps
		          << ") " << Median(pcgMs) << " ms | " << (test.sweeps ? "WoP + refinement" : "pure WoP")
		          << " " << Median(walkMs) << " ms | worst RMSE " << worst << " / " << test.target
		          << (worst <= test.target ? "  pass" : "  MISSED") << std::endl;

		for (int i = 0; i < trials; ++i)
		{
			const int seed = 1001 + i;
			write("no_reuse", seed, walk(seed, false));
			if (test.sweeps) write("refine_only", seed, deterministic());
		}
	}
}
} // namespace

int main(int argc, char** argv)
try
{
	if (argc != 5) throw std::invalid_argument("Pass model directory, CSV destination, CPU workers and trials.");
	const auto workers = std::stoi(argv[3]);
	const auto trials = std::stoi(argv[4]);
	if (workers < 1 || trials < 2 || trials > 10000) throw std::invalid_argument("Invalid workers or trial count.");
	std::ofstream csv(argv[2]);
	if (!csv) throw std::runtime_error("Cannot create the solver benchmark CSV.");
	csv << "scene,workers,scope,queries,target,input_rmse,seed,method,pcg_steps,wop_walks,refinement_sweeps,"
	       "solve_ms,rmse,passed,paths,reused,shared_graph_ms\n" << std::setprecision(12);
	for (bool studio : {true, false}) Measure(argv[1], studio, unsigned(workers), trials, csv);
	csv.close();
	if (!csv) throw std::runtime_error("Incomplete solver benchmark CSV.");
	std::cout << "Saved paired trials and ablations in " << argv[2] << '\n';
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}
