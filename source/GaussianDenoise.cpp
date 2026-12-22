#include "GaussianDenoise.h"
#include "PDESampler.h"
#include <chrono>
#include <stdexcept>

GaussianScene GaussianDenoise::Observe(const GaussianScene& scene, double noise, uint64_t seed)
{
	if (!(noise >= 0 && noise <= 0.5))
		throw std::invalid_argument("Use an RGB noise standard deviation from 0 to 0.5.");
	GaussianScene observations;
	// The graph reads no view-dependent SH. The renderer keeps the
	// original coefficients and swaps only the evaluated DC vectors.
	observations.splats = scene.splats;
	if (noise == 0) return observations;
	PDESampler rng(seed ^ 0x875ca4e0cf16a72bULL);
	for (auto& g : observations.splats)
	{
		if (!g.Active()) continue;
		Color rgb = g.BaseColor();
		for (int channel = 0; channel < 3; ++channel)
		{
			// Box-Muller with a separate stream from the PDE path samples.
			const double radius = std::sqrt(-2 * std::log1p(-rng.Random01()));
			const double normal = radius * std::cos(glm::two_pi<double>() * rng.Random01());
			rgb[channel] = float(std::clamp(double(rgb[channel]) + noise * normal, 0.0, 1.0));
		}
		g.dc = (rgb - Color(0.5f)) / Gaussian::C0;
	}
	return observations;
}

GaussianDenoise::Result GaussianDenoise::Solve(const GaussianScene& observed, double strength,
                                               const PDESolver::Options& sampling, unsigned workers,
                                               const std::vector<double>& confidence, int sweeps)
{
	if (!(strength > 0 && std::isfinite(strength)) || !workers)
		throw std::invalid_argument("Use a positive finite color smoothing strength and worker count.");
	using Clock = std::chrono::steady_clock;
	const auto start = Clock::now();
	const GaussianGraph graph(observed, workers, GaussianGraph::Guidance::RESTORATION, confidence);
	const auto& nodes = graph.GetNodes();
	Result result;
	result.graphSeconds = std::chrono::duration<double>(Clock::now() - start).count();
	result.active = nodes.size();
	result.input.reserve(observed.splats.size());
	for (const auto& g : observed.splats) result.input.push_back(g.dc);
	result.restored = result.input;

	// Minimize ||c - observed||_M^2 + strength * c^T L c for each channel.
	// One graph walk estimates all three components of the screened solve.
	std::vector<Vector3d> rgb;
	rgb.reserve(nodes.size());
	for (const auto& node : nodes)
		rgb.emplace_back(observed.splats[node.splat].BaseColor());
	const auto beginWalk = Clock::now();
	auto solved = confidence.empty() ? graph.SolveRGB(rgb, strength, sampling, workers) :
	                                  graph.SolveEdgeProbes(rgb, strength, sampling, workers);
	if (!confidence.empty())
	{
		result.sweeps = sweeps;
		graph.RefineRGB(rgb, solved.estimate, strength, sweeps, workers);
	}
	result.walkSeconds = std::chrono::duration<double>(Clock::now() - beginWalk).count();
	result.probes = solved.probes;
	result.paths = solved.paths;
	result.reused = solved.reused;
	for (size_t i = 0; i < nodes.size(); ++i)
		result.restored[nodes[i].splat] = Color((solved.estimate[i] - Vector3d(0.5)) / double(Gaussian::C0));

	// The reference solves each color channel to convergence independently.
	// Time only the solver in both cases. SH conversion and scoring follow.
	result.reference = result.input;
	const auto beginPCG = Clock::now();
	const auto reference = graph.ImplicitRGB(rgb, strength, workers);
	result.referenceSeconds = std::chrono::duration<double>(Clock::now() - beginPCG).count();
	double squared = 0;
	for (size_t i = 0; i < nodes.size(); ++i)
	{
		result.reference[nodes[i].splat] = Color((reference[i] - Vector3d(0.5)) / double(Gaussian::C0));
		const auto error = solved.estimate[i] - reference[i];
		squared += glm::dot(error, error);
	}
	result.implicitRMSE = std::sqrt(squared / (3 * nodes.size()));
	return result;
}
