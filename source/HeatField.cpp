#include "HeatPaths.h"
#include "HeatBall.h"
#include "HeatProbe.h"
#include "HeatRadius.h"
#include "PDESampler.h"
#include "PDEThreads.h"
#include <stdexcept>

namespace
{
using Problem = PDESolver::HeatProblem;
using HeatPaths::Cache;

double Uniform(PDESampler& rng) { return (double(rng.NextSeed() >> 12) + 0.5) * 0x1.0p-52; }

double Checked(double value)
{
	if (!std::isfinite(value))
		throw std::runtime_error("Non-finite temperature in space-time heat replay.");
	return value;
}

struct Pair
{
	Vector3d direction;
	HeatBall::SurvivorRadius radius;

	// The sampled direction here is independent of the trajectory. In
	// a centered ball every radius has uniform angle given survival.
	double Initial(const Problem& problem, const Vector3d& p, double r, double t) const
	{
		const Vector3d offset = (r * radius.At(t / (r * r))) * direction;
		return 0.5 * (Checked(problem.initial(p + offset)) + Checked(problem.initial(p - offset)));
	}
};

struct Integral
{
	double value = 0, mass = 0;

	void Add(double weight, double x)
	{
		value += weight * x;
		mass += weight;
	}
};

struct Frame
{
	double time, budget, firstSurvival;
	Integral local, outgoing, launches;
};

double RadicalInverse(unsigned i, unsigned base)
{
	const double factor = 1.0 / base;
	double scale = factor, sum = 0;
	while (i)
	{
		sum += scale * (i % base);
		scale *= factor;
		i /= base;
	}
	return sum;
}

double Wrap(double x) { return x < 1 ? x : x - 1; }

// Random shifts keep each angular sample uniform. The initial radius
// visits each equal-probability stratum once, even for very few walks.
struct Strata
{
	double z, phi, radius, clock;

	explicit Strata(PDESampler& rng)
	    : z(Uniform(rng)), phi(Uniform(rng)), radius(Uniform(rng)), clock(Uniform(rng)) {}

	Pair Sample(unsigned i, int count) const
	{
		const double h = Wrap(z + RadicalInverse(i, 2));
		const double angle = glm::two_pi<double>() * Wrap(phi + RadicalInverse(i, 3));
		const double s = std::sqrt(std::max(0., 1 - h * h));
		return {{s * std::cos(angle), s * std::sin(angle), h},
		        HeatBall::SurvivorRadius((i + radius) / count)};
	}
};

// Compute the killed initial-data integral in the query's own probe.
// The first centered sub-ball has a known survival probability. From
// its exit onward follow ordinary WoS inside the unit probe only.
uint64_t Local(const Problem& problem, const HeatPaths::Interior& field, size_t q, const Vector3d& a,
               double radius, PDESampler& seeds, std::vector<Frame>& frames)
{
	const auto& x = field.points[q];
	const double offset = glm::length(a);
	const double first = radius * (1 - offset);
	const HeatBall::Law center(0, 1);
	const Strata strata(seeds);
	uint64_t steps = 0;
	for (auto& frame : frames)
		frame.firstSurvival = 1 - center.Evaluate(frame.budget / (first * first)).cdf;

	for (int i = 0; i < field.walks; ++i)
	{
		const Pair pair = strata.Sample(i, field.walks);
		for (auto& frame : frames)
		{
			if (frame.firstSurvival == 0)
				break;
			frame.local.Add(frame.firstSurvival, pair.Initial(problem, x, first, frame.budget));
		}
		if (offset == 0)
			continue;

		// Give every trajectory its own stream. Increasing the horizon
		// cannot shift any subsequent trajectory's random variates.
		const uint64_t seed = seeds.NextSeed();
		double elapsed = first * first * center.Quantile(Wrap(strata.clock + RadicalInverse(i, 5)));
		if (elapsed >= frames.back().budget)
			continue;
		PDESampler rng(seed);
		Vector3d p = a + (1 - offset) * rng.UniformSampleSphere();
		auto it = std::upper_bound(frames.begin(), frames.end(), elapsed,
		                           [](double t, const Frame& f) { return t < f.budget; });
		for (int jump = 0; it != frames.end(); ++jump)
		{
			const double d = 1 - glm::length(p);
			if (d <= HeatPaths::PROBE_SHELL)
				break;
			if (jump == 10000)
				throw std::runtime_error("Probe-local heat walk reached its step limit.");
			++steps;
			const double r = radius * d;
			const double end = elapsed + r * r * rng.SampleHeatExitTime();
			const Vector3d world = x + radius * (p - a);
			for (; it != frames.end() && it->budget < end; ++it)
				it->local.Add(1, pair.Initial(problem, world, r, it->budget - elapsed));
			p += d * rng.UniformSampleSphere();
			elapsed = end;
		}
	}
	return steps;
}

// An arriving walk either reaches the mesh or expires in one saved
// centered sphere. The reverse clock excludes every step before this exit.
double Continue(const Problem& problem, const Cache& cache, const HeatPaths::Exit& exit,
                const Pair& pair, double remaining, double time, double diffusivity)
{
	if (remaining <= 0)
		return Checked(problem.boundary(cache.feet[exit.path], std::min(time, -remaining / diffusivity)));
	const auto& steps = cache.interior->paths[exit.path];
	const auto step = std::lower_bound(steps.rbegin(), steps.rend(), remaining,
	                                   [](const HeatPaths::Segment& s, double t) { return s.remaining < t; });
	if (step == steps.rend())
		throw std::runtime_error("Invalid space-time heat suffix.");
	return pair.Initial(problem, step->center, step->radius, step->remaining - remaining);
}

struct Weights { double total = 0, starts = 0; };

// Select a probability interval with probability equal to its width.
// Conditional on that interval, integrate the arrival mass exactly. A
// narrow first interval avoids spending most work on almost impossible
// early exits. A complete interval needs just one clock for all frames.
struct ClockInterval
{
	double lower, upper, fraction;

	ClockInterval(double u, bool full)
	{
		if (full)
		{
			lower = 0;
			upper = 1;
			fraction = u;
			return;
		}
		lower = std::floor(8 * u) / 8;
		upper = lower + 0.125;
		if (lower == 0)
		{
			if (u < 1.0 / 256)
				upper = 1.0 / 256;
			else if (u < 1.0 / 32)
			{
				lower = 1.0 / 256;
				upper = 1.0 / 32;
			}
			else
				lower = 1.0 / 32;
		}
		fraction = (u - lower) / (upper - lower);
	}
};

Weights Outgoing(const Problem& problem, const Cache& cache, const HeatPaths::Query& query,
                 double diffusivity, PDESampler& rng, std::vector<Frame>& frames)
{
	const auto& probe = cache.probes[query.probe];
	const auto& a = query.position;
	const double r = glm::length(a);
	Weights weights;
	for (const auto& exit : probe.exits)
	{
		const bool launch = exit.path % cache.probes.size() == query.probe;
		const double direct = HeatWalk::PoissonDensity(a, exit.n);
		const double weight = direct * exit.invPdf;
		weights.total += weight;
		if (launch)
			weights.starts += direct;
		const double cosine = r == 0 ? 1 : std::clamp(glm::dot(a, exit.n) / r, -1.0, 1.0);
		const HeatBall::Law law(r, cosine);
		const double u = Uniform(rng);
		// Keep one launch fully integrated, even at one walk per probe.
		// This gives a positive mass once the first sphere's survival
		// has rounded to zero, independent of the other clock strata.
		const ClockInterval interval(u, exit.path == query.probe && r != 0);
		const Pair pair{rng.UniformSampleSphere(), HeatBall::SurvivorRadius(Uniform(rng))};
		if (law.Evaluate(frames.back().budget / probe.radiusSquared).cdf <= interval.lower)
			continue;
		double fullClock = -1;
		for (auto& frame : frames)
		{
			double probability = 1, clock = fullClock;
			if (fullClock < 0)
			{
				const double p = law.Evaluate(frame.budget / probe.radiusSquared).cdf;
				if (p <= interval.lower)
					continue;
				if (p >= interval.upper)
					clock = fullClock = law.Quantile(u);
				else
				{
					probability = (p - interval.lower) / (interval.upper - interval.lower);
					clock = law.Quantile(interval.lower + interval.fraction * (p - interval.lower));
				}
			}
			const double age = std::max(0., frame.budget - probe.radiusSquared * clock);
			const double value = Continue(problem, cache, exit, pair, exit.delay - age, frame.time, diffusivity);
			frame.outgoing.Add(weight * probability, value);
			if (launch)
				frame.launches.Add(direct * probability, value);
		}
	}
	return weights;
}

// Two positive estimates of complementary masses. Normalize their sum
// once, keeping constants and the maximum principle for every walk count.
double Combine(const Integral& local, int walks, const Integral& outgoing, double weight)
{
	const double mass = local.mass / walks + outgoing.mass / weight;
	if (!(mass > 0))
		throw std::runtime_error("Empty space-time heat reconstruction.");
	return Checked((local.value / walks + outgoing.value / weight) / mass);
}
} // namespace

PDESolver::HeatResult SpaceTimeHeat::EvaluateField(const PDESolver::HeatProblem& problem, const std::vector<double>& times,
                                                  double diffusivity) const
{
	HeatPaths::ValidateTimes(times, diffusivity);
	const auto& cache = *mCache;
	if (!cache.interior)
		throw std::logic_error("Nonuniform heat data requires Storage::Interior.");
	if (!problem.initial || !problem.boundary || !std::isfinite(times.back() * diffusivity))
		throw std::invalid_argument("Invalid heat field or time scale.");
	const auto& field = *cache.interior;
	const size_t count = cache.queries.size();
	const size_t first = std::upper_bound(times.begin(), times.end(), 0.) - times.begin();
	PDESolver::HeatResult result;
	result.frames.resize(times.size());
	for (size_t i = 0; i < times.size(); ++i)
	{
		auto& frame = result.frames[i];
		frame.values.resize(count);
		frame.startsOnly.resize(count);
		frame.probes = cache.stats.probes;
		if (i >= first)
		{
			frame.paths = cache.stats.paths;
			frame.reused = cache.stats.reused;
		}
	}
	PDESampler seeder(field.seed ^ 0x83a7e28d673b951fULL);
	std::vector<uint64_t> seeds(count), steps(count);
	for (auto& seed : seeds)
		seed = seeder.NextSeed();
	PDEThreads::Run(count, cache.workers, [&](size_t q) {
		const auto& query = cache.queries[q];
		for (size_t i = 0; i < first; ++i)
		{
			auto& frame = result.frames[i];
			frame.values[q] = frame.startsOnly[q] = Checked(problem.initial(field.points[q]));
		}
		if (first == times.size())
			return;
		if (query.probe == HeatPaths::Query::SHELL)
		{
			for (size_t i = first; i < times.size(); ++i)
			{
				auto& frame = result.frames[i];
				frame.values[q] = frame.startsOnly[q] = Checked(problem.boundary(query.position, times[i]));
			}
			return;
		}
		PDESampler rng(seeds[q]);
		std::vector<Frame> frames(times.size() - first);
		for (size_t i = first; i < times.size(); ++i)
		{
			frames[i - first].time = times[i];
			frames[i - first].budget = times[i] * diffusivity;
		}
		const double radius = std::sqrt(cache.probes[query.probe].radiusSquared);
		steps[q] = Local(problem, field, q, query.position, radius, rng, frames);
		const auto weights = Outgoing(problem, cache, query, diffusivity, rng, frames);
		for (size_t j = 0; j < frames.size(); ++j)
		{
			const auto& f = frames[j];
			auto& frame = result.frames[j + first];
			frame.values[q] = Combine(f.local, field.walks, f.outgoing, weights.total);
			frame.startsOnly[q] = Combine(f.local, field.walks, f.launches, weights.starts);
		}
	});
	result.steps = cache.stats.steps;
	for (auto n : steps)
		result.steps += n;
	return result;
}
