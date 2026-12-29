#include "HeatPaths.h"
#include "HeatBall.h"
#include "HeatProbe.h"
#include "PDESampler.h"
#include "PDEThreads.h"
#include <stdexcept>

namespace
{
struct Visit
{
	size_t probe;
	HeatPaths::Exit exit;
};

struct Path
{
	std::vector<Visit> visits;
	Vector3d foot;
	int steps = 0;
};

void Trace(const BVH& mesh, const HeatWalk::Grid& grid, size_t pathId, const SpaceTimeHeat::Settings& settings,
           PDESampler& rng, Path& path)
{
	const auto& probes = grid.GetProbes();
	const size_t launch = pathId % probes.size();
	const Vector3d direction = rng.UniformSampleSphere();
	path.visits.push_back({launch, {direction, 1, 0, pathId}});
	Vector3d p = probes[launch].World(direction);
	for (; path.steps < 10000; ++path.steps)
	{
		const double radius = mesh.ClosestPoint(p, path.foot);
		if (radius <= settings.epsilon)
		{
			// Each visit initially holds the time until the next exit.
			// Accumulate backwards to avoid subtracting nearly equal clocks.
			double suffix = 0;
			for (auto it = path.visits.rbegin(); it != path.visits.rend(); ++it)
			{
				suffix += it->exit.delay;
				it->exit.delay = suffix;
			}
			if (!std::isfinite(suffix))
				throw std::runtime_error("Non-finite heat path delay.");
			return;
		}

		// Decide to record the visit before sampling its exit. A path
		// contributes at most once to each probe, even if it comes back.
		const size_t next = settings.reuse ? grid.FindProbe(p) : probes.size();
		if (next < probes.size() && std::none_of(path.visits.begin(), path.visits.end(),
		                                      [next](const Visit& v) { return v.probe == next; }))
		{
			const auto& probe = probes[next];
			const Vector3d a = probe.GetLocalPosition(p);
			const Vector3d n = rng.SampleExit(a);
			const double r = glm::length(a);
			const double cosine = r == 0 ? 1 : std::clamp(glm::dot(a, n) / r, -1.0, 1.0);
			const double u = (double(rng.NextSeed() >> 12) + 0.5) * 0x1.0p-52;
			const double time = r == 0 ? rng.SampleHeatExitTime() : HeatBall::Law(r, cosine).Quantile(u);
			// Earlier probes need the sampled clock for this segment.
			// Queries attached here will integrate it out independently.
			path.visits.back().exit.delay += probe.radius * probe.radius * time;
			path.visits.push_back({next, {n, 1 / HeatWalk::PoissonDensity(a, n), 0, pathId}});
			p = probe.World(n);
		}
		else
		{
			path.visits.back().exit.delay += radius * radius * rng.SampleHeatExitTime();
			p += radius * rng.UniformSampleSphere();
		}
	}
	throw std::runtime_error("Space-time heat walk reached the step limit. Check the mesh and epsilon.");
}

void TraceBatches(const BVH& mesh, const HeatWalk::Grid& grid, const SpaceTimeHeat::Settings& settings,
                  HeatPaths::Cache& cache)
{
	PDESampler seeder(settings.seed);
	constexpr size_t BATCH = 4096;
	for (size_t first = 0; first < cache.feet.size(); first += BATCH)
	{
		const size_t count = std::min(BATCH, cache.feet.size() - first);
		std::vector<Path> paths(count);
		std::vector<uint64_t> seeds(count);
		for (auto& seed : seeds)
			seed = seeder.NextSeed();
		PDEThreads::Run(count, settings.workers, [&](size_t i) {
			PDESampler rng(seeds[i]);
			Trace(mesh, grid, first + i, settings, rng, paths[i]);
		});

		// Merge in launch order so results do not depend on thread scheduling.
		for (size_t i = 0; i < count; ++i)
		{
			const auto& path = paths[i];
			cache.feet[first + i] = path.foot;
			cache.stats.steps += path.steps;
			cache.stats.reused += path.visits.size() - 1;
			for (const auto& visit : path.visits)
				cache.probes[visit.probe].exits.push_back(visit.exit);
		}
	}
}
} // namespace

std::shared_ptr<const HeatPaths::Cache> HeatPaths::Build(const PDESolver& solver, const std::vector<Vector3d>& points,
                                                        const SpaceTimeHeat::Settings& settings)
{
	if (settings.walks < 1 || !std::isfinite(settings.epsilon) || settings.epsilon <= 0 || settings.workers == 0)
		throw std::invalid_argument("Invalid space-time heat walk count, epsilon or worker count.");

	auto cache = std::make_shared<HeatPaths::Cache>();
	cache->workers = settings.workers;
	cache->queries.resize(points.size());
	const BVH& mesh = solver.GetBVH();
	std::vector<PDEProbes::Query> interior;
	for (size_t i = 0; i < points.size(); ++i)
	{
		const Vector3d& p = points[i];
		if (!std::isfinite(glm::dot(p, p)))
			throw std::invalid_argument("Non-finite query.");
		Vector3d foot;
		const double radius = mesh.ClosestPoint(p, foot);
		if (radius <= settings.epsilon)
			cache->queries[i] = {foot, HeatPaths::Query::SHELL};
		else if (!mesh.Contains(p))
			throw std::invalid_argument("Query outside PDE domain.");
		else
			interior.push_back({i, radius});
	}

	if (!interior.empty())
	{
		const HeatWalk::Grid grid(points, interior,
		                          [](const Vector3d& p, double r) { return HeatWalk::Probe{p, r}; });
		const auto& probes = grid.GetProbes();
		if (probes.size() > cache->feet.max_size() / settings.walks)
			throw std::length_error("Too many space-time heat paths.");
		cache->feet.resize(probes.size() * settings.walks);
		cache->probes.reserve(probes.size());
		for (const auto& probe : probes)
		{
			cache->probes.push_back({probe.radius * probe.radius, {}});
			cache->probes.back().exits.reserve(settings.walks);
		}
		for (const auto& q : interior)
		{
			const size_t id = grid.FindProbe(points[q.id]);
			const auto& probe = probes.at(id);
			cache->queries[q.id] = {probe.GetLocalPosition(points[q.id]), id};
		}
		TraceBatches(mesh, grid, settings, *cache);
	}

	auto& stats = cache->stats;
	stats.probes = cache->probes.size();
	stats.paths = cache->feet.size();
	stats.bytes = cache->queries.size() * sizeof(HeatPaths::Query) + stats.probes * sizeof(HeatPaths::Probe) +
	              stats.paths * sizeof(Vector3d) + (stats.paths + stats.reused) * sizeof(HeatPaths::Exit);
	return cache;
}
