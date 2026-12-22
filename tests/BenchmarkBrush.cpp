#include "GaussianBrush.h"
#include "GaussianCapture.h"
#include "PDEThreads.h"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace
{
using RGB = GaussianGraph::RGB;
using Clock = std::chrono::steady_clock;
constexpr double TARGET = 2.0 / 255; // RMS error in requested RGB deltas, before display clamping.

double Milliseconds(Clock::time_point start)
{
	return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

double Median(std::vector<double> values)
{
	std::sort(values.begin(), values.end());
	return (values[values.size() / 2] + values[(values.size() - 1) / 2]) / 2;
}

// A single drag over a socket housing or across the near wing. One press
// followed by six motion events. Use exactly the live brush's visibility test.
std::vector<BrushStroke> Stripe(bool studio)
{
	std::vector<BrushStroke> path;
	const int x = studio ? 268 : 230, y = studio ? 330 : 356;
	for (int i = 0; i <= 6; ++i)
	{
		const int u = (6 * x + i * (studio ? -1 : 102)) / 6;
		const int v = (6 * y + i * (studio ? 67 : -41)) / 6;
		path.push_back({i ? path.back().x : u, i ? path.back().y : v, u, v,
		                studio ? 16 : 10, BrushStroke::PALETTE[0], !i});
	}
	return path;
}

// Solve each channel independently to convergence outside the timing.
RGB Reference(const GaussianBrush& brush, unsigned workers)
{
	const auto& delta = brush.Delta();
	RGB result(brush.Rows().size());
	PDEThreads::Run(3, workers, [&](size_t channel) {
		std::vector<double> values(delta.size());
		const auto c = int(channel);
		for (size_t i = 0; i < delta.size(); ++i) values[i] = delta[i][c];
		const auto x = brush.Graph().ImplicitStep(values, GaussianBrush::STRENGTH);
		for (size_t i = 0; i < result.size(); ++i) result[i][c] = x[brush.Rows()[i]];
	});
	return result;
}

bool Measure(const std::filesystem::path& models, bool studio, unsigned workers, int trials, std::ofstream& csv)
{
	const std::string name = studio ? "studio" : "plane";
	std::vector<double> weights;
	const auto scene = GaussianScene::LoadPLY(models / (name + ".ply"), &weights);
	const auto start = Clock::now();
	GaussianBrush brush(scene, weights, workers);
	brush.SetCamera(studio ? GaussianCapture::STUDIO_CAMERA : GaussianCapture::PLANE_CAMERA);
	const auto setup = Milliseconds(start);
	const auto path = Stripe(studio);
	const PDESolver::Options options{PDESolver::WALK_ON_PROBES, BrushStroke::WALKS};
	// Time complete edits separately. Each replay starts with the original
	// colors. Undo and the window system are outside the interval.
	std::vector<std::vector<double>> edits(path.size());
	std::vector<double> update, walk, pcg;
	for (int trial = -1; trial < trials; ++trial)
	{
		for (size_t i = 0; i < path.size(); ++i)
		{
			const auto begin = Clock::now();
			if (!brush.Paint(path[i], options)) throw std::runtime_error("The test stroke missed the model.");
			const auto ms = Milliseconds(begin);
			if (trial < 0) continue;
			edits[i].push_back(ms);
			update.push_back(ms);
		}
		if (!brush.Undo() || brush.Edited() != brush.Original()) throw std::runtime_error("Stroke undo failed.");
	}

	double worst = 0, worstPCG = 0;
	for (size_t i = 0; i < path.size(); ++i)
	{
		// Freeze this event's actual input, including the previous edits.
		// No reference value enters a walk or a later event.
		if (!brush.Paint(path[i], options)) throw std::runtime_error("Missing benchmark selection.");
		const auto& rows = brush.Rows();
		const auto& input = brush.Delta();
		const auto ref = Reference(brush, workers);
		const auto error = [&](const RGB& result, bool local) {
			double total = 0;
			for (size_t j = 0; j < rows.size(); ++j)
			{
				const auto d = result.at(local ? j : rows[j]) - ref[j];
				total += glm::dot(d, d);
			}
			if (!std::isfinite(total)) throw std::runtime_error("Non-finite brush result.");
			return std::sqrt(total / (3 * rows.size()));
		};

		// Give full-graph PCG the first budget that meets the same limit,
		// including zero if the unsmoothed brush already qualifies.
		int steps = 0;
		double pcgError = error(input, false);
		while (pcgError > TARGET)
		{
			if (++steps > 128) throw std::runtime_error("PCG missed the error limit.");
			pcgError = error(brush.Graph().ImplicitRGB(input, GaussianBrush::STRENGTH, workers, steps), false);
		}
		worstPCG = std::max(worstPCG, pcgError);
		for (int trial = -1; trial < trials; ++trial)
		{
			auto sample = options;
			sample.seed = uint64_t(1001 + trial);
			double a = 0, b = 0, e = 0;
			const auto runPCG = [&] {
				if (!steps) return;
				const auto begin = Clock::now();
				const auto result = brush.Graph().ImplicitRGB(input, GaussianBrush::STRENGTH, workers, steps);
				a = Milliseconds(begin);
				if (error(result, false) != pcgError) throw std::runtime_error("PCG changed across repeats.");
			};
			const auto runWoP = [&] {
				const auto begin = Clock::now();
				const auto result = brush.Graph().QueryRGB(input, GaussianBrush::STRENGTH, sample, rows, workers);
				b = Milliseconds(begin);
				e = error(result.estimate, true);
			};
			if (trial % 2) { runWoP(); runPCG(); }
			else { runPCG(); runWoP(); }
			if (trial < 0) continue;
			pcg.push_back(a);
			walk.push_back(b);
			worst = std::max(worst, e);
			csv << name << ',' << workers << ',' << i << ',' << rows.size() << ',' << sample.seed << ','
			    << steps << ',' << sample.walks << ',' << a << ',' << b << ',' << pcgError << ',' << e
			    << ',' << edits[i][trial] << ',' << setup << '\n';
		}
	}
	std::cout << name << " | " << walk.size() << " updates | WoP " << Median(walk) << " ms | full PCG "
	          << Median(pcg) << " ms | worst RGB RMSE " << worst << " and " << worstPCG
	          << " | WoP including selection and redraw " << Median(update) << " ms | setup " << setup << " ms\n";
	return worst <= TARGET;
}
} // namespace

int main(int argc, char** argv)
try
{
	if (argc != 5) throw std::invalid_argument("Pass model directory, CSV path, worker count and trials.");
	const auto workers = std::stoi(argv[3]), trials = std::stoi(argv[4]);
	if (workers < 1 || trials < 1 || trials > 10000) throw std::invalid_argument("Invalid workers or trial count.");
	std::ofstream csv(argv[2]);
	csv << "scene,workers,event,selected,seed,pcg_steps,walks,pcg_ms,wop_ms,pcg_rmse,wop_rmse,edit_seed1_ms,setup_ms\n"
	    << std::setprecision(12);
	if (!csv) throw std::runtime_error("Cannot create brush benchmark CSV.");
	std::cout << workers << " CPU workers | RGB RMSE limit " << TARGET << '\n';
	const bool studio = Measure(argv[1], true, unsigned(workers), trials, csv);
	const bool plane = Measure(argv[1], false, unsigned(workers), trials, csv);
	csv.close();
	if (!csv) throw std::runtime_error("Incomplete benchmark CSV.");
	if (!studio || !plane) throw std::runtime_error("At least one stroke exceeded the accuracy limit.");
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}
