#include "GaussianGraph.h"
#include "TestChecks.h"
#include <numeric>

namespace
{
using RGB = GaussianGraph::RGB;
using Options = PDESolver::Options;

double Error(const RGB& a, const RGB& b)
{
	Check(a.size() == b.size(), "Wrong RGB result size");
	double error = 0;
	for (size_t i = 0; i < a.size(); ++i)
	{
		const auto d = a[i] - b[i];
		error += glm::dot(d, d);
	}
	return std::sqrt(error / (3 * a.size()));
}

void Analytic()
{
	GaussianScene scene;
	scene.splats.emplace_back();
	scene.splats.emplace_back().center.x = 1;
	const Options one{PDESolver::WALK_ON_PROBES, 1};
	const GaussianGraph graph(scene, 2, GaussianGraph::Guidance::RESTORATION, {2, 0.5});
	const auto& nodes = graph.GetNodes();
	const double t = 0.35 * nodes.front().degree;
	const RGB values{{0, 1, 0}, {1, 1, 0}};
	const double a = nodes[0].mass, b = nodes[1].mass;
	const double d = a * b + t * (a + b);
	const RGB exact{{t * b / d, 1, 0}, {(a + t) * b / d, 1, 0}};
	auto result = graph.SolveEdgeProbes(values, 0.35, one, 2);
	Check(Error(result.estimate, exact) < 1e-13, "Closed pair failed to sum the internal bounces");
	Check(Error(graph.ImplicitRGB(values, 0.35, 2), exact) < 1e-13, "RGB PCG disagrees on a closed pair");
	auto q = graph.QueryRGB(values, 0.35, one, {1, 0, 1}, 3);
	Check(q.paths == 2 && Error(q.estimate, {exact[1], exact[0], exact[1]}) < 1e-13, "Lost RGB query order");
	graph.RefineRGB(values, result.estimate, 0.35, 8, 2);
	Check(Error(result.estimate, exact) < 1e-13, "Refinement moved the fixed point");

	scene.splats[1].opacity = 0;
	const GaussianGraph singleton(scene);
	const RGB oneColor{{0.8, 0.3, 0.1}};
	const auto isolated = singleton.SolveEdgeProbes(oneColor, 1, one, 2);
	Check(isolated.paths == 0 && isolated.estimate == oneColor &&
	      singleton.ImplicitRGB(oneColor, 1, 1) == oneColor, "Isolated splat changed");
	Check(singleton.QueryRGB(oneColor, 1, one, {}, 1).estimate.empty(), "Empty query did work");
	ExpectError([&] { graph.QueryRGB(values, 1, one, {2}, 1); }, "Invalid row was accepted");
	ExpectError([&] { graph.SolveEdgeProbes(values, 1, {}, 0); }, "Invalid worker count");
	ExpectError([&] { graph.SolveEdgeProbes(values, 1, {PDESolver::WALK_ON_SPHERES, 1}, 2); }, "Invalid walk type");
	ExpectError([&] { graph.QueryRGB(values, 1, {PDESolver::WALK_ON_PROBES, 0}, {0}, 1); }, "Invalid budget");
	ExpectError([&] { graph.ImplicitRGB(oneColor, 0.35, 2); }, "Missing input");
	ExpectError([&] { graph.ImplicitRGB(values, 0.35, 2, -1); }, "Invalid CG budget");
	ExpectError([&] { graph.RefineRGB(values, result.estimate, 1, -1, 1); }, "Invalid sweep count");
	ExpectError([&] { graph.RefineRGB(result.estimate, result.estimate, 1, 2, 1); }, "Aliased refinement");
}

void CheckWalks()
{
	GaussianScene scene;
	std::vector<double> weights;
	// Multiple partially filled work tiles and unequal observation support.
	for (int y = 0; y < 37; ++y)
		for (int x = 0; x < 43; ++x)
		{
			auto& g = scene.splats.emplace_back();
			g.center = {x, y, 0};
			weights.push_back(0.03 + (x + 3 * y) % 7);
		}
	GaussianGraph graph(scene, 4, GaussianGraph::Guidance::RESTORATION, weights);
	RGB values;
	for (const auto& node : graph.GetNodes())
	{
		Check(node.mass == weights[node.splat], "Confidence was lost during spatial packing");
		values.emplace_back(0.5 + 0.4 * std::sin(node.splat * 0.14), 0, 0.7);
	}
	const auto exact = graph.ImplicitRGB(values, 0.35, 4);
	Check(exact == graph.ImplicitRGB(values, 0.35, 1), "PCG reductions depend on workers");
	Check(Error(graph.ImplicitRGB(values, 0.35, 4, 2), exact) > 1e-5, "PCG ignored its iteration cap");
	std::vector<double> red;
	for (const auto& v : values) red.push_back(v.x);
	const auto scalar = graph.ImplicitStep(red, 0.35);
	for (size_t i = 0; i < exact.size(); ++i)
		Check(std::abs(exact[i].x - scalar[i]) < 1e-9 && exact[i].y == 0 && std::abs(exact[i].z - 0.7) < 1e-12,
		      "Different RGB stopping times corrupted a channel");

	const Options sampling{PDESolver::WALK_ON_PROBES, 3, 0.0005, 31};
	const auto serial = graph.SolveEdgeProbes(values, 0.35, sampling, 1);
	auto parallel = graph.SolveEdgeProbes(values, 0.35, sampling, 4);
	Check(parallel.paths == 3 * values.size() && parallel.reused > 0 && serial.reused == parallel.reused &&
	      serial.estimate == parallel.estimate, "Scheduling changed path reuse");
	const auto rawError = Error(parallel.estimate, exact);
	graph.RefineRGB(values, parallel.estimate, 0.35, 0, 3);
	Check(serial.estimate == parallel.estimate, "Zero sweeps altered the walk");
	graph.RefineRGB(values, parallel.estimate, 0.35, 8, 4);
	Check(Error(parallel.estimate, exact) < 0.25 * rawError, "Refinement failed to reduce variance");

	std::vector<uint32_t> rows(128);
	std::iota(rows.begin(), rows.end(), 0u);
	const auto independent = graph.SolveEdgeProbes(values, 0.35, sampling, 4, false);
	const auto query = graph.QueryRGB(values, 0.35, sampling, rows, 4, false);
	Check(query.paths == rows.size() * 3 && !query.reused &&
	      std::equal(query.estimate.begin(), query.estimate.end(), independent.estimate.begin()),
	      "Selected row walks do not reproduce independent full launches");
	const auto cached = graph.QueryRGB(values, 0.35, sampling, rows, 4);
	Check(cached.reused > 0 && cached.estimate == graph.QueryRGB(values, 0.35, sampling, rows, 1).estimate,
	      "Local continuation cache is missing or nondeterministic");
	const auto longer = graph.QueryRGB(values, 0.35, {PDESolver::WALK_ON_PROBES, 1024}, rows, 4);
	const RGB target(exact.begin(), exact.begin() + rows.size());
	Check(Error(longer.estimate, target) < 0.006 && Error(longer.estimate, target) < Error(cached.estimate, target),
	      "The probe estimate failed to approach the reference");
}
} // namespace

int main()
try
{
	Analytic();
	CheckWalks();
	return 0;
}
catch (const std::exception& error)
{
	std::cerr << error.what() << '\n';
	return 1;
}
