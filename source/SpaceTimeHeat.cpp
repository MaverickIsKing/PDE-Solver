#include "SpaceTimeHeat.h"
#include "HeatBall.h"
#include "HeatPaths.h"
#include "HeatProbe.h"
#include "PDEThreads.h"
#include <stdexcept>

namespace
{
using Cache = HeatPaths::Cache;
using Query = HeatPaths::Query;
using Response = SpaceTimeHeat::Response;
using Normalization = SpaceTimeHeat::Normalization;

struct Moment
{
	double age; // t - onset
	double budget; // diffusivity * age, in squared world units
};

struct Sum
{
	double value = 0, starts = 0, rate = 0, diffusion = 0;
};

double Checked(double value)
{
	if (!std::isfinite(value))
		throw std::overflow_error("Non-finite space-time heat value or derivative.");
	return value;
}

// Integrate the first probe clock conditional on n. Only the cached suffix
// is random here. The mass includes exits whose clocks exceed the budget.
void AddInterior(const Cache& cache, size_t q, const std::vector<double>& changes, const std::vector<Moment>& times,
                 double diffusivity, bool derivatives, Normalization normalization, Response& result)
{
	const Query& query = cache.queries[q];
	const auto& probe = cache.probes[query.probe];
	const Vector3d& a = query.position;
	const double r = glm::length(a);
	const double inverse = 1 / probe.radiusSquared;
	std::vector<Sum> sums(times.size());
	double mass = 0, launchMass = 0;
	for (const auto& exit : probe.exits)
	{
		const bool launch = exit.path % cache.probes.size() == query.probe;
		const double direct = HeatWalk::PoissonDensity(a, exit.n);
		const double weight = direct * exit.invPdf;
		const double divisor = normalization == Normalization::Mass ? weight : 1.0;
		mass += divisor;
		if (launch)
			launchMass += normalization == Normalization::Mass ? direct : 1;

		const double amplitude = changes[exit.path] * weight;
		const double launchAmplitude = changes[exit.path] * direct;
		if (amplitude == 0 || times.back().budget <= exit.delay)
			continue;
		const double cosine = r == 0 ? 1 : std::clamp(glm::dot(a, exit.n) / r, -1.0, 1.0);
		const HeatBall::Law law(r, cosine);
		const auto active = std::upper_bound(times.begin(), times.end(), exit.delay,
		                                     [](double delay, const Moment& t) { return delay < t.budget; });
		// Once the CDF is one, all later frames get the same contribution.
		const double end = exit.delay + HeatBall::Law::Saturation * probe.radiusSquared;
		size_t f = size_t(active - times.begin());
		for (; f < times.size() && times[f].budget < end; ++f)
		{
			const auto value = law.Evaluate((times[f].budget - exit.delay) * inverse);
			auto& sum = sums[f];
			sum.value += amplitude * value.cdf;
			if (launch)
				sum.starts += launchAmplitude * value.cdf;
			if (derivatives && value.density != 0)
			{
				const double gradient = amplitude * value.density * inverse;
				sum.rate += gradient * diffusivity;
				sum.diffusion += gradient * times[f].age;
			}
		}
		for (; f < times.size(); ++f)
		{
			sums[f].value += amplitude;
			if (launch)
				sums[f].starts += launchAmplitude;
		}
	}

	const size_t offset = result.frames.size() - times.size();
	for (size_t j = 0; j < sums.size(); ++j)
	{
		const size_t f = offset + j;
		auto& frame = result.frames[f];
		frame.values[q] = Checked(frame.values[q] + sums[j].value / mass);
		frame.startsOnly[q] = Checked(frame.startsOnly[q] + sums[j].starts / launchMass);
		if (derivatives)
		{
			result.rate[f][q] = Checked(result.rate[f][q] + sums[j].rate / mass);
			result.diffusivityDerivative[f][q] = Checked(result.diffusivityDerivative[f][q] + sums[j].diffusion / mass);
		}
	}
}
} // namespace

SpaceTimeHeat::SpaceTimeHeat(const PDESolver& solver, const std::vector<Vector3d>& points, const Settings& settings,
                             Storage storage)
    : mCache(HeatPaths::Build(solver, points, settings, storage))
{
}

const SpaceTimeHeat::Stats& SpaceTimeHeat::GetStats() const { return mCache->stats; }

void HeatPaths::ValidateTimes(const std::vector<double>& times, double diffusivity)
{
	if (!(diffusivity > 0) || !std::isfinite(diffusivity))
		throw std::invalid_argument("Expected positive finite diffusivity.");
	if (times.empty() || !std::is_sorted(times.begin(), times.end()) ||
	    std::any_of(times.begin(), times.end(), [](double t) { return t < 0 || !std::isfinite(t); }))
		throw std::invalid_argument("Expected finite nonnegative observation times in ascending order.");
}

SpaceTimeHeat::Response SpaceTimeHeat::Evaluate(const Problem& problem, const std::vector<double>& times,
                                               double diffusivity, bool derivatives, Normalization normalization) const
{
	HeatPaths::ValidateTimes(times, diffusivity);
	if (!std::isfinite(problem.initial) ||
	    (normalization != Normalization::Mass && normalization != Normalization::Count))
		throw std::invalid_argument("Invalid initial temperature or normalization.");
	for (const auto& jump : problem.jumps)
		if (!jump.change || !std::isfinite(jump.time) || jump.time < 0)
			throw std::invalid_argument("Invalid boundary jump.");

	const auto& cache = *mCache;
	const size_t count = cache.queries.size();
	Response result;
	result.frames.resize(times.size());
	for (size_t f = 0; f < times.size(); ++f)
	{
		auto& frame = result.frames[f];
		frame.values.assign(count, problem.initial);
		frame.startsOnly = frame.values;
		frame.probes = cache.stats.probes;
		if (times[f] > 0)
		{
			frame.paths = cache.stats.paths;
			frame.reused = cache.stats.reused;
		}
	}
	if (derivatives)
	{
		result.rate.assign(times.size(), std::vector<double>(count));
		result.diffusivityDerivative = result.rate;
	}

	// One change at a time bounds temporary storage independently of the
	// schedule length. Evaluate user callbacks serially, once per path.
	std::vector<double> changes(cache.feet.size());
	for (const auto& jump : problem.jumps)
	{
		std::vector<Moment> active;
		for (double t : times)
			if (t > 0 && t >= jump.time)
				active.push_back({t - jump.time, Checked(diffusivity * (t - jump.time))});
		if (active.empty())
			continue;
		for (size_t q = 0; q < count; ++q)
		{
			const auto& query = cache.queries[q];
			if (query.probe != Query::SHELL)
				continue;
			const double amount = Checked(jump.change(query.position));
			for (size_t f = times.size() - active.size(); f < times.size(); ++f)
			{
				auto& frame = result.frames[f];
				frame.values[q] = Checked(frame.values[q] + amount);
				frame.startsOnly[q] = frame.values[q];
			}
		}
		if (active.back().age == 0 || cache.feet.empty())
			continue;
		for (size_t i = 0; i < changes.size(); ++i)
			changes[i] = Checked(jump.change(cache.feet[i]));
		PDEThreads::Run(count, cache.workers, [&](size_t q) {
			if (cache.queries[q].probe != Query::SHELL)
				AddInterior(cache, q, changes, active, diffusivity, derivatives, normalization, result);
		});
	}
	return result;
}
