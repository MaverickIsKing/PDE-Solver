#include "GaussianGraph.h"
#include "TestChecks.h"
#include <numeric>

namespace
{
GaussianScene Grid(int width, int height)
{
	GaussianScene scene;
	for (int y = 0; y < height; ++y)
		for (int x = 0; x < width; ++x)
		{
			Gaussian g;
			g.center = {x, y, 0};
			g.scale = {0.7f, 0.7f, 0.1f};
			scene.splats.push_back(g);
		}
	return scene;
}

// A brute-force search checks the short-leaf traversal and deterministic
// ties across the 50-candidate cutoff. Strongly elongated splats make the
// Euclidean shortlist and the final metric select different neighbors.
void CheckNearest()
{
	auto scene = Grid(13, 11);
	for (auto& g : scene.splats) g.scale = Vector3f(3, 0.5, 0.1);
	const GaussianGraph graph(scene, 4);
	const auto& nodes = graph.GetNodes();
	std::vector<std::vector<double>> expected(nodes.size(), std::vector<double>(nodes.size()));
	const double eps = 1e-10 * 18;
	for (uint32_t i = 0; i < nodes.size(); ++i)
	{
		std::vector<std::pair<double, uint32_t>> best;
		for (uint32_t j = 0; j < nodes.size(); ++j)
			if (i != j)
			{
				const auto d = scene.splats[i].center - scene.splats[j].center;
				best.emplace_back(glm::dot(d, d), j);
			}
		std::sort(best.begin(), best.end());
		best.resize(50);
		for (auto& [distance, j] : best)
		{
			const auto d = scene.splats[i].center - scene.splats[j].center;
			distance = d.x * d.x / (18 + eps) + d.y * d.y / (0.5 + eps);
		}
		std::sort(best.begin(), best.end());
		for (size_t k = 0; k < 10; ++k)
		{
			const auto [d, j] = best[k];
			const double w = 0.5 * std::exp(-0.5 * d);
			expected[i][j] += w;
			expected[j][i] += w;
		}
	}
	for (size_t i = 0; i < nodes.size(); ++i)
	{
		for (const auto& e : nodes[i].edges)
		{
			Check(std::abs(e.weight - expected[i][e.to]) < 1e-10, "Wrong k-d tree neighbor");
			expected[i][e.to] = 0;
		}
		Check(std::all_of(expected[i].begin(), expected[i].end(), [](double w) { return w == 0; }),
		      "Missing k-d tree neighbor");
	}
}

// A two-vertex graph fits entirely in one probe. This checks the exact
// inverse block and the independent PCG reference against a closed form.
void CheckPair()
{
	auto scene = Grid(2, 1);
	scene.splats[0].scale = scene.splats[1].scale = Vector3f(1);
	GaussianGraph graph(scene);
	const double w = std::exp(-0.25);
	Check(std::abs(graph.GetNodes()[0].degree - w) < 1e-9, "Wrong combined covariance");
	const PDESolver::HeatOptions options{1, 0.3, 2, {PDESolver::WALK_ON_PROBES, 8}, 1};
	auto field = graph.SolveHeat({1, 0}, options);
	const auto& last = field.frames.back();
	const double right = (0.3 * w) / (1 + 0.6 * w);
	Check(field.paths == 0 && field.probes == 1 && !field.reused, "Closed probe launched a path");
	Check(std::abs(last.reference[1] - right) < 1e-10 && std::abs(last.estimate[1] - right) < 1e-10,
	      "Pair diffusion disagrees with the analytic solution");
	scene.splats[1].boundary = 1;
	scene.splats[1].conductivity = 0.5f;
	scene.splats[1].dc.r = 0.4f / Gaussian::C0;
	const double adjusted = GaussianGraph(scene).GetNodes()[1].degree;
	Check(std::abs(adjusted - w * (2.0 / 3) * std::exp(-1 - 2 * 0.4 * 0.4)) < 1e-7,
	      "Appearance, material or boundary conductance is wrong");

	scene.splats[0].opacity = 0.019f;
	field = GaussianGraph(scene).SolveHeat({0.7}, options);
	Check(field.active.size() == 1 && field.active.front() == 1 && !field.edges &&
	      std::abs(field.frames.back().estimate[0] - 0.7) < 1e-12, "Inactive splat leaked into graph");
	scene.splats[1].opacity = 0;
	ExpectError([&] { GaussianGraph invalid(scene); }, "Accepted an empty active graph");
}

// Two close parallel surfaces. A thin normal axis should stop cross-sheet
// leakage, while spherical Gaussians connect the sheets at this spacing.
void CheckSheets()
{
	auto scene = Grid(41, 31);
	const size_t sheet = scene.splats.size();
	scene.splats.reserve(2 * sheet);
	for (size_t i = 0; i < sheet; ++i)
	{
		auto other = scene.splats[i];
		other.center.z = 0.5f;
		scene.splats.push_back(other);
	}
	std::vector<double> initial(2 * sheet);
	initial[sheet / 2] = 1;
	auto leak = [&]() {
		const GaussianGraph graph(scene, 3);
		auto out = graph.ImplicitStep(initial, 1.0);
		return std::accumulate(out.begin() + sheet, out.end(), 0.0);
	};
	const auto thin = leak();
	for (auto& g : scene.splats) g.scale.z = 0.7f;
	const auto round = leak();
	std::cout << "Other-sheet heat: oriented " << thin << ", isotropic " << round << '\n';
	Check(thin < 0.001 && round > 0.1, "Thin splats failed to separate nearby sheets");
}

// A vector-valued solve must use the same launches, conditional stopping
// weights and intermediate exits as the three corresponding scalar solves.
void CheckRGB()
{
	const GaussianGraph graph(Grid(8, 7), 2);
	const PDESolver::HeatOptions options{1, 0.7, 2, {PDESolver::WALK_ON_PROBES, 32}, 3};
	std::vector<Vector3d> observed;
	for (size_t i = 0; i < graph.GetNodes().size(); ++i)
		observed.emplace_back(0.02 * i, 0.4, i % 2);
	const auto rgb = graph.SolveRGB(observed, options.duration, options.sampling, options.workers);
	Check(rgb.paths && rgb.reused && rgb.estimate.size() == observed.size(), "Missing shared RGB walks");
	for (int channel = 0; channel < 3; ++channel)
	{
		std::vector<double> values;
		for (const auto& color : observed) values.push_back(color[channel]);
		const auto scalar = graph.SolveHeat(values, options);
		Check(rgb.probes == scalar.probes && rgb.paths == scalar.paths && rgb.reused == scalar.reused,
		      "RGB and scalar paths disagree");
		for (size_t i = 0; i < values.size(); ++i)
			Check(std::abs(rgb.estimate[i][channel] - scalar.frames.back().estimate[i]) < 1e-12,
			      "RGB and scalar estimates disagree");
	}
	observed.pop_back();
	ExpectError([&] { graph.SolveRGB(observed, 1, options.sampling, 2); }, "Missing RGB samples accepted");
}

void CheckWalks()
{
	auto scene = Grid(16, 12);
	for (size_t i = 0; i < scene.splats.size(); ++i)
		scene.splats[i].opacity = 0.25f + 0.08f * (i % 10);
	const GaussianGraph graph(scene, 3);
	const auto& nodes = graph.GetNodes();
	std::vector<double> initial;
	for (const auto& node : nodes)
	{
		const auto d = scene.splats[node.splat].center - Vector3f(5, 5, 0);
		initial.push_back(std::exp(-0.13 * glm::dot(d, d)));
		double sum = 0;
		for (const auto& e : node.edges)
		{
			const auto& reverse = nodes[e.to].edges;
			const auto match = std::find_if(reverse.begin(), reverse.end(), [&](const auto& r) {
				return r.to == node.splat && r.weight == e.weight;
			});
			Check(e.weight > 0 && match != reverse.end(), "Graph edge is not symmetric");
			sum += e.weight;
		}
		Check(sum == node.degree, "Wrong diagonal degree");
	}
	PDESolver::HeatOptions options{1, 1.5, 5, {PDESolver::WALK_ON_PROBES, 512}, 1};
	const auto serial = graph.SolveHeat(initial, options);
	options.workers = 3;
	const auto parallel = GaussianGraph(scene, 3).SolveHeat(initial, options);
	const auto finalOnly = graph.SolveHeat(initial, options, false);
	Check(finalOnly.frames.size() == 1 && finalOnly.frames.front().estimate == serial.frames.back().estimate &&
	      finalOnly.frames.front().reference == serial.frames.back().reference && finalOnly.maxError == serial.maxError,
	      "Script and playback results disagree");
	Check(serial.paths && serial.reused && serial.reused <= serial.paths &&
	      serial.reused == parallel.reused && serial.startsOnly == parallel.startsOnly, "No reproducible probe reuse");
	Check(serial.frames[0].estimate == initial && serial.frames.back().time == options.duration,
	      "Incorrect heat endpoints");
	for (size_t i = 0; i < serial.frames.size(); ++i)
	{
		const auto& f = serial.frames[i];
		Check(f.estimate == parallel.frames[i].estimate && f.reference == parallel.frames[i].reference,
		      "Changing graph worker count changed results");
		for (double u : f.estimate) Check(u >= -1e-12 && u <= 1 + 1e-12, "Heat maximum principle failed");
	}
	Check(std::abs(serial.referenceDrift) < 1e-10 && std::abs(serial.heatDrift) < 0.01,
	      "Mass-weighted heat drift too large");
	Check(serial.frames.back().rmse < 0.015, "Graph walks disagree with the implicit solve");

	const auto flat = graph.SolveHeat(std::vector<double>(nodes.size(), 0.35), options);
	Check(flat.frames.back().rmse < 1e-12, "A constant should be a fixed point");
	double low = 0, high = 0, starts = 0;
	for (uint64_t seed = 1; seed <= 6; ++seed)
	{
		options.sampling.seed = seed;
		options.sampling.walks = 8;
		low += graph.SolveHeat(initial, options).frames.back().rmse;
		options.sampling.walks = 128;
		const auto more = graph.SolveHeat(initial, options);
		high += more.frames.back().rmse;
		starts += more.startsRMSE;
	}
	std::cout << "Six-seed mean RMSE: 8 walks " << low / 6 << ", 128 walks " << high / 6
	          << ", launch only " << starts / 6 << '\n';
	Check(high < 0.5 * low && high < starts, "Graph walk convergence or reuse regression");
	options.sampling.walks = 1;
	Check(std::isfinite(graph.SolveHeat(initial, options).frames.back().rmse), "One walk did not cover all gates");
	options.sampling.method = PDESolver::WALK_ON_SPHERES;
	ExpectError([&] { graph.SolveHeat(initial, options); }, "Graph silently accepted a sphere walk");
}
} // namespace

int main()
try
{
	CheckNearest();
	CheckPair();
	CheckSheets();
	CheckRGB();
	CheckWalks();
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}
