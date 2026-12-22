#include "GaussianBrush.h"
#include "BrushReference.h"
#include "GaussianSharing.h"
#include "BrushStatistics.h"
#include "TestChecks.h"
#include <array>
#include <chrono>
#include <fstream>
#include <random>

namespace
{
using namespace Study;
using GaussianSharing::Usage;
using GaussianSharing::Recipients;
using Method = GaussianRGB::Method;
using Clock = std::chrono::steady_clock;
constexpr int TRIALS = 64, PRIMARY = 128;
constexpr unsigned WORKERS = 6;
constexpr std::array<int, 4> budgets{8, 32, PRIMARY, 512};
constexpr std::array<Method, 3> methods{Method::Independent, Method::Probes, Method::Shared};
constexpr const char* names[] = {"independent", "probes", "shared"};

struct Sample
{
	std::array<double, 3> ms{};
	size_t bytes = 0, steps = 0;
	double error = 0;
	double Time() const { return Median({ms[0], ms[1], ms[2]}); }
	double Cost() const { return Time() * error * error; }
};

struct Summary
{
	std::vector<double> times[3], errors[3], bytes[3];
	Usage sharing;

	void Report(int walks) const
	{
		std::cout << walks << " paths per input, mean recipients " << double(sharing.links) / sharing.paths
		          << " (first hop " << double(sharing.firstLinks) / sharing.paths << "), p50 "
		          << sharing.Quantile(0.5) << ", p95 " << sharing.Quantile(0.95)
		          << ", multi % " << 100.0 * sharing.multiple / sharing.paths
		          << ", weight-adjusted " << sharing.effective / sharing.paths << '\n';
		for (int a = 0; a < 3; ++a)
			std::cout << "  " << names[a] << " median RGB RMSE " << Median(errors[a]) << ", "
			          << Median(times[a]) << " ms, " << Median(bytes[a]) / 1024 << " KiB\n";
	}
};

// Separate randomization of the workload and measurement order. Avoid
// implementation-defined differences in standard library distributions.
size_t Pick(std::mt19937_64& rng, size_t n)
{
	const uint64_t cutoff = (uint64_t(0) - n) % n;
	uint64_t v;
	do { v = rng(); } while (v < cutoff);
	return size_t(v % n);
}

template<size_t N>
std::array<int, N> Order(std::mt19937_64& rng)
{
	std::array<int, N> order{};
	for (size_t i = 0; i < N; ++i)
	{
		order[i] = int(i);
		std::swap(order[i], order[Pick(rng, i + 1)]);
	}
	return order;
}

Usage Measure(const GaussianGraph& graph, const Dab& dab, const RGB& exact, GaussianRGB::Options options,
              const std::array<int, 3>& order, std::array<Sample, 3>& samples)
{
	const GaussianRGB solver(graph);
	std::array<RGB, 3> answers;
	size_t paths = 0;
	for (int pass = 0; pass < 3; ++pass)
		for (int k = 0; k < 3; ++k)
		{
			// Every algorithm occupies each timing position exactly once.
			const int a = order[(k + pass) % 3];
			const auto start = Clock::now();
			auto result = solver.Query(dab.ids, dab.source, options, WORKERS, methods[a]);
			auto& s = samples[a];
			s.ms[pass] = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
			if (!pass && !k) paths = result.paths;
			Check(result.paths == paths && result.paths > 0, "Unequal path counts.");
			if (!pass)
			{
				s.bytes = result.bytes;
				s.steps = result.steps;
				s.error = RMSE(result.delta, exact);
				answers[a] = std::move(result.delta);
			}
			else Check(answers[a] == result.delta && s.steps == result.steps && s.bytes == result.bytes,
			           "Repeated query changed outputs or storage.");
		}

	// The untimed replay checks all transitions and counts recipient IDs.
	// Its trajectory logs are excluded from the normal working set.
	GaussianRGB::Routes alone, shared;
	const auto p = solver.Query(dab.ids, dab.source, options, WORKERS, Method::Probes, &alone);
	const auto s = solver.Query(dab.ids, dab.source, options, WORKERS, Method::Shared, &shared);
	Check(p.delta == answers[1] && s.delta == answers[2] && alone == shared && p.steps == s.steps,
	      "Path reuse must not change any trajectory.");
	const auto usage = Recipients(graph, dab.ids, shared, options.walks);
	Check(usage.paths == paths, "Missing paths in audit.");
	return usage;
}

void Write(std::ofstream& csv, const std::string& scene, int edit, const BrushStroke& stroke,
           GaussianRGB::Options options, size_t selected, const std::array<int, 3>& order,
           const std::array<Sample, 3>& samples, const Usage& usage)
{
	for (int a = 0; a < 3; ++a)
	{
		const auto& s = samples[a];
		const auto paths = usage.paths;
		csv << scene << ',' << edit << ',' << stroke.x << ',' << stroke.y << ',' << stroke.color
		    << ',' << options.seed << ',' << selected << ',' << options.walks << ',' << names[a]
		    << ',' << order[0] << order[1] << order[2] << ',' << paths << ',' << s.steps << ',' << s.bytes
		    << ',' << s.error << ',' << s.ms[0] << ',' << s.ms[1] << ',' << s.ms[2] << ',' << s.Time()
		    << ',' << s.Cost() << ',';
		if (methods[a] == Method::Shared)
		{
			csv << usage.links << ',' << usage.firstLinks << ',' << usage.multiple << ',' << usage.effective / paths << ',';
			// Bin k (one-based) counts paths used by exactly k outputs.
			for (size_t k = 1; k < usage.histogram.size(); ++k)
			{
				if (k > 1) csv << '|';
				csv << usage.histogram[k];
			}
		}
		else csv << paths << ',' << paths << ",0,1," << paths;
		csv << '\n';
	}
}

void Experiment(const std::filesystem::path& models, bool studio, std::ofstream& csv)
{
	const std::string sceneName = studio ? "studio" : "plane";
	std::vector<double> confidence;
	const auto scene = GaussianScene::LoadPLY(models / (sceneName + ".ply"), &confidence);
	GaussianBrush brush(scene, confidence, WORKERS);
	brush.SetCamera(studio ? STUDIO_CAMERA : PLANE_CAMERA);
	const auto& points = brush.Picks();
	Check(!points.empty(), "No visible splats.");
	// This reference also materializes the same graph for all methods.
	const Reference reference(brush.Graph(), WORKERS);
	std::mt19937_64 workload(studio ? 8731703 : 9136059), timing(studio ? 7589167 : 3517091);
	std::array<Summary, budgets.size()> summary;
	Pairs comparisons[2];
	std::cout << sceneName << "  " << scene.splats.size() << " splats, " << points.size() << " selectable\n";
	for (int edit = 1; edit <= TRIALS; ++edit)
	{
		const auto p = points[Pick(workload, points.size())];
		const auto ink = BrushStroke::PALETTE[Pick(workload, 4)];
		const auto seed = workload();
		const BrushStroke stroke{p.x, p.y, p.x, p.y, 12, ink, true};
		Check(brush.Paint(stroke, {PRIMARY, seed}), "The benchmark selection is empty.");
		const Dab dab{brush.Rows(), brush.Delta()};
		const auto editor = brush.LastSolve().delta;
		Check(brush.Undo() && !brush.Changed() && brush.Edited() == brush.Original(), "Edit undo failed.");
		const auto exact = reference.Solve(dab);
		for (auto b : Order<budgets.size()>(timing))
		{
			const GaussianRGB::Options options{budgets[b], seed};
			const auto order = Order<3>(timing);
			std::array<Sample, 3> samples;
			const auto usage = Measure(brush.Graph(), dab, exact, options, order, samples);
			auto& totals = summary[b];
			totals.sharing.Add(usage);
			for (int a = 0; a < 3; ++a)
			{
				totals.times[a].push_back(samples[a].Time());
				totals.errors[a].push_back(samples[a].error);
				totals.bytes[a].push_back(double(samples[a].bytes));
			}
			if (options.walks == PRIMARY)
			{
				Check(samples[2].error == RMSE(editor, exact), "Study and editor disagree.");
				for (int a = 0; a < 2; ++a) comparisons[a].Add(samples[a].Cost(), samples[2].Cost());
			}
			Write(csv, sceneName, edit, stroke, options, dab.ids.size(), order, samples, usage);
		}
		if (!(edit % 16)) std::cout << edit << "/" << TRIALS << " edits complete.\n" << std::flush;
	}
	for (size_t i = 0; i < budgets.size(); ++i) summary[i].Report(budgets[i]);
	comparisons[0].Report("MSE x ms (independent, shared)");
	comparisons[1].Report("MSE x ms (probes, shared)");
	csv.flush();
	if (!csv) throw std::runtime_error("Cannot write study CSV.");
}
} // namespace

int main(int argc, char** argv)
try
{
	Check(argc == 3, "Pass the model directory and CSV destination.");
	std::ofstream csv(argv[2]);
	Check(bool(csv), "Cannot open study CSV.");
	csv << std::setprecision(17)
	    << "scene,edit,x,y,argb,seed,targets,walks,method,order,paths,steps,peak_bytes,rmse,"
	    << "ms_1,ms_2,ms_3,median_ms,mse_ms,links,first_links,multi_paths,effective_mean,recipient_histogram\n";
	Experiment(argv[1], false, csv);
	Experiment(argv[1], true, csv);
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}
