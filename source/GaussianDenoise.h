#pragma once
#include "GaussianGraph.h"

// The reconstruction takes only the observations. In a synthetic test the
// uncorrupted appearance stays with the evaluator, outside the graph.
namespace GaussianDenoise
{
struct Result
{
	std::vector<Color> input, restored, reference; // SH DC, including inactive splats
	size_t active = 0, probes = 0;
	uint64_t paths = 0, reused = 0;
	int sweeps = 0;
	double implicitRMSE = 0;
	double graphSeconds = 0, walkSeconds = 0, referenceSeconds = 0;
};

GaussianScene Observe(const GaussianScene& scene, double noise, uint64_t seed);
Result Solve(const GaussianScene& observed, double strength, const PDESolver::Options& sampling, unsigned workers,
             const std::vector<double>& confidence = {}, int sweeps = 8);
} // namespace GaussianDenoise
