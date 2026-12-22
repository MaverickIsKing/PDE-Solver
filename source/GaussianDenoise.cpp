#include "GaussianDenoise.h"
#include "PDESampler.h"
#include "PDEThreads.h"
#include <array>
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
                                               const std::vector<double>& confidence)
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
	const auto solved = graph.SolveRGB(rgb, strength, sampling, workers);
	result.walkSeconds = std::chrono::duration<double>(Clock::now() - beginWalk).count();
	result.probes = solved.probes;
	result.paths = solved.paths;
	result.reused = solved.reused;
	for (size_t i = 0; i < nodes.size(); ++i)
		result.restored[nodes[i].splat] = Color((solved.estimate[i] - Vector3d(0.5)) / double(Gaussian::C0));

	// This comparison uses an independent implicit solve for each channel.
	result.reference = result.input;
	const auto beginPCG = Clock::now();
	std::array<double, 3> errors{};
	PDEThreads::Run(3, workers, [&](size_t channel) {
		const auto c = int(channel);
		std::vector<double> values(nodes.size());
		for (size_t i = 0; i < nodes.size(); ++i)
			values[i] = rgb[i][c];
		const auto reference = graph.ImplicitStep(values, strength);
		for (size_t i = 0; i < nodes.size(); ++i)
		{
			result.reference[nodes[i].splat][c] = float((reference[i] - 0.5) / Gaussian::C0);
			const double error = solved.estimate[i][c] - reference[i];
			errors[c] += error * error;
		}
	});
	result.referenceSeconds = std::chrono::duration<double>(Clock::now() - beginPCG).count();
	result.implicitRMSE = std::sqrt((errors[0] + errors[1] + errors[2]) / (3 * nodes.size()));
	return result;
}
