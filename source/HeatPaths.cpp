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
	size_t first = 0;
	Vector3d entry{0};
};

struct Path
{
	std::vector<Visit> visits;
	Vector3d foot;
	int steps = 0;
};

// Resolve an intermediate probe with ordinary centered spheres. The
// displacement of a surviving particle can then be sampled in *any*
// of these steps, without conditioning a bridge on a later exit.
Vector3d CrossProbe(const HeatWalk::Probe& probe, Vector3d a, PDESampler& rng,
                    std::vector<HeatPaths::Segment>& segments)
{
	for (int i = 0; i < 10000; ++i)
	{
		const double r = 1 - glm::length(a);
		if (r <= HeatPaths::PROBE_SHELL)
		{
			// Finish the direction from the exact Poisson law. The omitted
			// mean clock in unit coordinates is (1-|a|^2)/6 <= 3.34e-7.
			return r > 0 ? rng.SampleExit(a) : glm::normalize(a);
		}
		const double radius = r * probe.radius;
		segments.push_back({probe.World(a), radius, radius * radius * rng.SampleHeatExitTime()});
		a += r * rng.UniformSampleSphere();
	}
	throw std::runtime_error("An intermediate heat probe reached the step limit.");
}

void Trace(const BVH& mesh, const HeatWalk::Grid& grid, size_t pathId, const SpaceTimeHeat::Settings& settings,
           PDESampler& rng, Path& path, std::vector<HeatPaths::Segment>* segments)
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
			if (segments)
			{
				double remaining = 0;
				for (auto it = segments->rbegin(); it != segments->rend(); ++it)
				{
					remaining += it->remaining;
					it->remaining = remaining;
				}
				if (!std::isfinite(remaining))
					throw std::runtime_error("Non-finite heat trajectory.");
				for (auto& visit : path.visits)
					visit.exit.delay = visit.first == segments->size() ? 0 : (*segments)[visit.first].remaining;
				// The trajectory is immutable from here on. Do not keep the
				// geometric growth slack of every launch through all replays.
				segments->shrink_to_fit();
				return;
			}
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
			if (segments)
			{
				const Vector3d n = CrossProbe(probe, a, rng, *segments);
				path.visits.push_back({next, {n, 1, 0, pathId}, segments->size(), a});
				p = probe.World(n);
				continue;
			}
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
			const double delay = radius * radius * rng.SampleHeatExitTime();
			if (segments)
				segments->push_back({p, radius, delay});
			else
				path.visits.back().exit.delay += delay;
			p += radius * rng.UniformSampleSphere();
		}
	}
	throw std::runtime_error("Space-time heat walk reached the step limit. Check the mesh and epsilon.");
}

// Conditional on the visits to one probe, every proposal is known before
// its exit is drawn. Use the balance heuristic on small disjoint groups.
// This controls large P_query/P_entry ratios with bounded work per exit.
void Balance(std::vector<Path>& paths, size_t probes)
{
	std::vector<std::vector<Visit*>> visits(probes);
	for (auto& path : paths)
		for (auto& v : path.visits)
			visits[v.probe].push_back(&v);
	constexpr size_t GROUP = 32;
	for (const auto& group : visits)
		for (size_t i = 0; i < group.size(); i += GROUP)
		{
			const size_t end = std::min(group.size(), i + GROUP);
			for (size_t j = i; j < end; ++j)
			{
				auto& exit = group[j]->exit;
				double sum = 0;
				for (size_t k = i; k < end; ++k)
				{
					const auto& entry = group[k]->entry;
					sum += entry == Vector3d(0) ? 1 : HeatWalk::PoissonDensity(entry, exit.n);
				}
				exit.invPdf = double(end - i) / sum;
			}
		}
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
			Trace(mesh, grid, first + i, settings, rng, paths[i],
			      cache.interior ? &cache.interior->paths[first + i] : nullptr);
		});

		if (cache.interior && settings.reuse)
			Balance(paths, cache.probes.size());
		// Merge in launch order so results do not depend on thread scheduling.
		for (size_t i = 0; i < count; ++i)
		{
			const auto& path = paths[i];
			cache.feet[first + i] = path.foot;
			cache.stats.steps += cache.interior ? cache.interior->paths[first + i].size() : path.steps;
			cache.stats.reused += path.visits.size() - 1;
			for (const auto& visit : path.visits)
				cache.probes[visit.probe].exits.push_back(visit.exit);
		}
	}
}
} // namespace

std::shared_ptr<const HeatPaths::Cache> HeatPaths::Build(const PDESolver& solver, const std::vector<Vector3d>& points,
                                                        const SpaceTimeHeat::Settings& settings,
                                                        SpaceTimeHeat::Storage storage)
{
	if (settings.walks < 1 || !std::isfinite(settings.epsilon) || settings.epsilon <= 0 || settings.workers == 0)
		throw std::invalid_argument("Invalid space-time heat walk count, epsilon or worker count.");

	auto cache = std::make_shared<HeatPaths::Cache>();
	if (storage == SpaceTimeHeat::Storage::Interior)
	{
		cache->interior = std::make_unique<Interior>();
		cache->interior->points = points;
		cache->interior->walks = settings.walks;
		cache->interior->seed = settings.seed;
	}
	else if (storage != SpaceTimeHeat::Storage::Boundary)
		throw std::invalid_argument("Unknown space-time heat storage mode.");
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
		if (cache->interior)
			cache->interior->paths.resize(cache->feet.size());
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
	if (cache->interior)
		stats.bytes += points.size() * sizeof(Vector3d) + stats.paths * sizeof(std::vector<Segment>) +
		               stats.steps * sizeof(Segment);
	return cache;
}
