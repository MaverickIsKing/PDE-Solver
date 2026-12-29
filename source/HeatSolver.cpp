#include "HeatWalk.h"
#include "PDEThreads.h"
#include "PDESampler.h"
#include "SpaceTimeHeat.h"
#include <optional>
#include <stdexcept>

namespace
{
constexpr double PI2 = glm::pi<double>() * glm::pi<double>();
}

// First exit of a walk starting at the center of a unit ball, diffusivity 1.
// With x = exp(-pi^2 t), the exit density divided by twice the exponential
// proposal is 1 - 4x^3 + 9x^8 - 16x^15 + ... . Once the terms decrease,
// even and odd partial sums bound the acceptance probability from below
// and above. Usually only two or three terms are needed.
double PDESampler::SampleHeatExitTime()
{
	for (;;)
	{
		const double x = Random01();
		// Earlier exits have probability below 3e-20. Avoid cancellation
		// in the alternating series near x = 1 and log(0) at x = 0.
		if (x == 0 || x > 0.95)
			continue;
		const double u = Random01();
		double sum = 1, previous = 1, power = 1, ratio = x;
		for (int n = 2; ; ++n)
		{
			ratio *= x * x;
			power *= ratio; // x^(n^2 - 1)
			const double term = n * n * power;
			sum += (n % 2 ? term : -term);
			if (term <= previous)
			{
				if (n % 2 == 0 && u < sum)
					return -std::log(x) / PI2;
				if (n % 2 == 1 && u >= sum)
					break;
			}
			previous = term;
		}
	}
}

// Sample the radius at time t given that the walk has not left the unit
// ball. An unconstrained Gaussian would leak heat across the mesh boundary.
// Both branches use the same absorbing heat kernel, in different series
// forms to avoid cancellation. See docs/Method.md for the densities.
double PDESampler::SampleHeatRadius(double t)
{
	if (!std::isfinite(t) || t < 0)
		throw std::invalid_argument("Invalid time for the heat kernel.");
	if (t == 0)
		return 0;
	if (t < 0.1)
	{
		for (;;)
		{
			// Squared length of three normals with variance 2t, using
			// one Box-Muller pair and one component of a second pair.
			const double c = std::cos(glm::two_pi<double>() * Random01());
			const double pair = -std::log(1 - Random01());
			const double single = -std::log(1 - Random01()) * c * c;
			const double r = 2 * std::sqrt(t * (pair + single));
			if (r >= 1 || r == 0)
				continue;
			// Reflected images at +/-2 and +/-4 correct the free density.
			double accept = 1;
			for (int k = 1; k <= 2; ++k)
				accept += ((r - 2 * k) * std::exp(-k * (k - r) / t) +
				           (r + 2 * k) * std::exp(-k * (k + r) / t)) / r;
			if (Random01() < accept)
				return r;
		}
	}

	// At longer times propose density 2r. Factor out the first exponential
	// from the spectral series. The remaining sine sum is bounded by 1.11
	// for t >= 0.1. Terms beyond n = 6 contribute less than 3e-20.
	for (;;)
	{
		const double r = std::sqrt(Random01());
		const double angle = glm::pi<double>() * r;
		double sum = std::sin(angle);
		for (int n = 2; n <= 6; ++n)
			sum += n * std::sin(n * angle) * std::exp(-(n * n - 1) * PI2 * t);
		if (1.11 * Random01() < sum)
			return r;
	}
}

namespace
{
// One path answers all observation times. For a frame at time T, walking
// backwards by elapsed seconds leaves T - elapsed on the boundary clock.
uint64_t TraceHeatWalk(Vector3d p, double radius, const BVH& mesh, const PDESolver::HeatProblem& problem,
                       const PDESolver::HeatOptions& options, PDESampler& rng,
                       const std::vector<double>& times, std::vector<double>& totals)
{
	const auto* constant = problem.ConstantInitial();
	const uint64_t seed = rng.NextSeed();
	std::optional<PDESampler> interior;
	if (!constant)
		interior.emplace(seed);
	double elapsed = 0;
	size_t frame = 1;
	for (int step = 1; step <= 10000; ++step)
	{
		const Vector3d direction = rng.UniformSampleSphere();
		const double scale = radius * radius / options.diffusivity;
		const double exit = elapsed + scale * rng.SampleHeatExitTime();
		while (frame < times.size() && times[frame] < exit)
		{
			if (constant)
			{
				totals[frame++] += constant->value;
				continue;
			}
			// Replaying the same random variates couples neighboring frames
			// without letting frame count change the spatial path. Both
			// opposite directions are uniform, so average the pair to cut noise.
			auto sampler = *interior;
			const double r = sampler.SampleHeatRadius((times[frame] - elapsed) / scale);
			const Vector3d offset = radius * r * direction;
			totals[frame] += 0.5 * (problem.initial(p + offset) + problem.initial(p - offset));
			++frame;
		}
		if (frame == times.size())
			return step;

		// This is the same maximal sphere jump as in the steady solver.
		p += radius * direction;
		elapsed = exit;
		Vector3d foot;
		radius = mesh.ClosestPoint(p, foot);
		if (radius <= options.sampling.epsilon)
		{
			for (; frame < times.size(); ++frame)
				totals[frame] += problem.boundary(foot, times[frame] - elapsed);
			return step;
		}
	}
	throw std::runtime_error("A heat walk reached the step limit. Check the mesh and epsilon.");
}
} // namespace

PDESolver::HeatResult PDESolver::SolveHeat(const HeatProblem& problem, const std::vector<Vector3d>& points,
                                           const HeatOptions& options) const
{
	const auto& sampling = options.sampling;
	if (sampling.method != WALK_ON_SPHERES && sampling.method != WALK_ON_PROBES &&
	    sampling.method != SPACE_TIME_WALK_ON_PROBES)
		throw std::invalid_argument("Unknown heat walk method.");
	if (!problem.initial || !problem.boundary || !(options.diffusivity > 0) || !(options.duration > 0) ||
	    !std::isfinite(options.diffusivity) || !std::isfinite(options.duration) ||
	    options.frames < 2 || options.frames > 241 || sampling.walks < 1 || options.workers == 0 ||
	    !std::isfinite(sampling.epsilon) || sampling.epsilon <= 0)
		throw std::invalid_argument("Invalid heat problem, time settings, walk count or epsilon");

	std::vector<double> times(options.frames);
	for (int i = 0; i < options.frames; ++i)
		times[i] = options.duration * (double(i) / (options.frames - 1));
	if (sampling.method == SPACE_TIME_WALK_ON_PROBES)
	{
		const SpaceTimeHeat cache(*this, points, {sampling.walks, sampling.epsilon, sampling.seed, options.workers},
		                          SpaceTimeHeat::Storage::Interior);
		return cache.EvaluateField(problem, times, options.diffusivity);
	}
	HeatResult result;
	result.frames.resize(options.frames);
	for (auto& frame : result.frames)
		frame.values.resize(points.size());

	// Use exact time-zero data and the same boundary shell for each method.
	std::vector<PDEProbes::Query> interior;
	for (size_t q = 0; q < points.size(); ++q)
	{
		const Vector3d& p = points[q];
		if (!std::isfinite(glm::dot(p, p)))
			throw std::invalid_argument("Non-finite query");
		Vector3d foot;
		const double radius = mBVH.ClosestPoint(p, foot);
		if (radius > sampling.epsilon && !mBVH.Contains(p))
			throw std::invalid_argument("Query outside PDE domain");
		// t = 0 is known exactly, including for points in the epsilon shell.
		result.frames[0].values[q] = problem.initial(p);
		if (radius <= sampling.epsilon)
		{
			for (int i = 1; i < options.frames; ++i)
				result.frames[i].values[q] = problem.boundary(foot, times[i]);
		}
		else
			interior.push_back({q, radius});
	}

	if (sampling.method == WALK_ON_PROBES)
	{
		for (auto& frame : result.frames)
			frame.startsOnly = frame.values;
		if (!interior.empty())
			HeatWalk::SolveProbes(mBVH, problem, options, points, interior, times, result);
		return result;
	}

	PDESampler seeder(sampling.seed);
	std::vector<uint64_t> seeds(points.size()), steps(interior.size());
	for (auto& seed : seeds)
		seed = seeder.NextSeed();
	PDEThreads::Run(interior.size(), options.workers, [&](size_t i) {
		const auto& q = interior[i];
		PDESampler rng(seeds[q.id]);
		std::vector<double> totals(options.frames);
		for (int j = 0; j < sampling.walks; ++j)
			steps[i] += TraceHeatWalk(points[q.id], q.distance, mBVH, problem, options, rng, times, totals);
		for (int frame = 1; frame < options.frames; ++frame)
			result.frames[frame].values[q.id] = totals[frame] / sampling.walks;
	});
	for (uint64_t count : steps)
		result.steps += count;
	for (int i = 1; i < options.frames; ++i)
		result.frames[i].paths = uint64_t(interior.size()) * sampling.walks;
	return result;
}
