#include "ClockVariance.h"
#include "HeatBall.h"
#include "HeatProbe.h"
#include "PDEThreads.h"
#include <numeric>
#include <stdexcept>

double ClockVariance(const HeatPaths::Cache& cache, const SpaceTimeHeat::Problem& pulse,
                     const std::vector<double>& times, double diffusivity,
                     const std::vector<PDESolver::Result>& expected)
{
	// The two edges of a pulse use the SAME clock. A sampled payoff
	// is a weighted Bernoulli with p = F(on budget) - F(off budget).
	const auto& rise = pulse.jumps.at(0);
	const bool falls = pulse.jumps.size() == 2;
	std::vector<double> variances(cache.queries.size());
	PDEThreads::Run(cache.queries.size(), cache.workers, [&](size_t q) {
		const auto& query = cache.queries[q];
		if (query.probe == HeatPaths::Query::SHELL)
			return;
		const auto& probe = cache.probes[query.probe];
		const auto& a = query.position;
		const double r = glm::length(a);
		double mass = 0, variance = 0;
		std::vector<double> means(times.size());
		for (const auto& exit : probe.exits)
		{
			const double weight = HeatWalk::PoissonDensity(a, exit.n) * exit.invPdf;
			mass += weight;
			const double value = weight * rise.change(cache.feet[exit.path]);
			const double mu = r == 0 ? 1 : std::clamp(glm::dot(a, exit.n) / r, -1., 1.);
			const HeatBall::Law law(r, mu);
			for (size_t f = 1; f < times.size(); ++f)
			{
				auto cdf = [&](double onset) {
					const double remaining = diffusivity * (times[f] - onset) - exit.delay;
					return law.Evaluate(remaining / probe.radiusSquared).cdf;
				};
				const double p = cdf(rise.time) - (falls ? cdf(pulse.jumps[1].time) : 0);
				means[f] += value * p;
				variance += value * value * p * (1 - p);
			}
		}
		for (size_t f = 1; f < times.size(); ++f)
			if (std::abs(means[f] / mass - expected[f].values[q]) > 1e-11)
				throw std::runtime_error("Conditional clock study used a different estimator or path set.");
		variances[q] = variance / (mass * mass);
	});
	return std::accumulate(variances.begin(), variances.end(), 0.) / ((times.size() - 1) * cache.queries.size());
}
