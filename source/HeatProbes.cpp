#include "HeatWalk.h"
#include "PDEThreads.h"
#include "PDESampler.h"
#include <limits>
#include <optional>
#include <stdexcept>

// In a unit probe, h(a) = (1-|a|^2)/|n-a|^3 is the Poisson density at n.
// Condition a centered step of radius r on eventually leaving at n. Its
// direction v has density h(a+r*v)/h(a). SampleExit supplies the inverse
// cube factor. Rejection supplies the numerator, bounded by 1-(|a|-r)^2.
Vector3d PDESampler::SampleProbeDirection(const Vector3d& a, double r, const Vector3d& n)
{
	const Vector3d delta = n - a;
	const double distance = glm::length(a);
	if (!(r >= 0 && r < 1 - distance && r * r < glm::dot(delta, delta)))
		throw std::invalid_argument("Conditioned sphere must lie inside its probe.");
	const Vector3d proposal = delta * (r / glm::dot(delta, delta));
	const double nearest = distance - r;
	const double bound = 1 - nearest * nearest;
	for (;;)
	{
		const Vector3d v = SampleExit(proposal);
		const Vector3d p = a + r * v;
		if (Random01() * bound < 1 - glm::dot(p, p))
			return v;
	}
}

namespace
{
using Options = PDESolver::HeatOptions;
using Problem = PDESolver::HeatProblem;

struct Probe
{
	Vector3d center;
	double radius;
	Vector3d GetLocalPosition(const Vector3d& p) const { return (p - center) / radius; }
	Vector3d World(const Vector3d& a) const { return center + radius * a; }
};
using Grid = PDEProbes::Grid<Probe>;

double PoissonDensity(const Vector3d& a, const Vector3d& n)
{
	const double d = glm::length(n - a);
	return (1 - glm::dot(a, a)) / (d * d * d);
}

// A regular step stores world coordinates and a uniform direction. A
// conditioned step stores unit-probe coordinates and its target exit n.
struct Step
{
	Vector3d p, n;
	double radius, scale, duration;
	const Probe* probe;

	double Initial(const Problem& problem, double time, PDESampler sampler) const
	{
		const double r = radius * sampler.SampleHeatRadius(time / scale);
		if (probe)
		{
			// Given survival in this step, the radius law is unchanged by
			// the mean-value property of h. Condition the direction at r.
			const Vector3d v = sampler.SampleProbeDirection(p, r, n);
			return problem.initial(probe->World(p + r * v));
		}
		return 0.5 * (problem.initial(p + r * n) + problem.initial(p - r * n));
	}
};

struct Exit
{
	size_t probe, firstStep;
	Vector3d n;
	double invPdf;
};

struct Path
{
	Exit launch;
	std::optional<Exit> reuse;
	std::vector<Step> steps;
	Vector3d foot{0};
};

// Connect a point to a chosen probe exit with a Doob h-transform. Each
// sub-sphere's exit time is independent of its direction, so the centered
// WoS clock still applies. Never assign the center's clock to an offset point.
void Connect(const Probe& probe, Vector3d a, const Vector3d& n, const Options& options,
             PDESampler& rng, std::vector<Step>& steps, double horizon)
{
	const double scale = probe.radius * probe.radius / options.diffusivity;
	if (a == Vector3d(0))
	{
		steps.push_back({probe.center, n, probe.radius, scale, scale * rng.SampleHeatExitTime(), nullptr});
		return;
	}

	// Cap the projection error even for probes close to the mesh shell.
	const double tolerance = std::clamp(options.sampling.epsilon / probe.radius, 1e-9, 1e-3);
	double elapsed = 0;
	for (int jump = 0; jump < 10000; ++jump)
	{
		const double d = glm::length(n - a);
		if (d <= tolerance)
			return;
		// Stay strictly inside and keep the rejection proposal away from
		// its pole. Local jumps need no additional mesh distance queries.
		const double r = std::min(0.98 * (1 - glm::length(a)), 0.65 * d);
		if (!(r > 0))
			throw std::runtime_error("Lost precision in a heat probe.");
		const double clock = scale * r * r;
		const double duration = clock * rng.SampleHeatExitTime();
		steps.push_back({a, n, r, clock, duration, &probe});
		elapsed += duration;
		if (elapsed > horizon)
			return;
		a += r * rng.SampleProbeDirection(a, r, n);
	}
	throw std::runtime_error("A heat probe connection reached the step limit.");
}

// Trace a continuation once. Cache the first visit to another probe as
// well as the launch. Start a full time budget at the second exit so its
// suffix can answer even the last frame without the original path prefix.
void TracePath(const Grid& grid, size_t id, const BVH& mesh, const Options& options, PDESampler& rng, Path& path)
{
	const auto& probes = grid.GetProbes();
	path.launch = {id, 0, rng.UniformSampleSphere(), 1.0};
	Vector3d p = probes[id].World(path.launch.n);
	double elapsed = 0;
	for (int jump = 0; jump < 10000; ++jump)
	{
		const double r = mesh.ClosestPoint(p, path.foot);
		if (r <= options.sampling.epsilon)
			return;
		if (!path.reuse)
		{
			const size_t next = grid.FindProbe(p);
			if (next < probes.size() && next != id)
			{
				const Probe& probe = probes[next];
				const Vector3d a = probe.GetLocalPosition(p);
				const Vector3d n = rng.SampleExit(a);
				Connect(probe, a, n, options, rng, path.steps, std::numeric_limits<double>::infinity());
				path.reuse = Exit{next, path.steps.size(), n, 1 / PoissonDensity(a, n)};
				elapsed = 0;
				p = probe.World(n);
				continue;
			}
		}
		const Vector3d v = rng.UniformSampleSphere();
		const double scale = r * r / options.diffusivity;
		const double duration = scale * rng.SampleHeatExitTime();
		path.steps.push_back({p, v, r, scale, duration, nullptr});
		elapsed += duration;
		if (elapsed > options.duration)
			return;
		p += r * v;
	}
	throw std::runtime_error("A heat probe path reached the step limit.");
}

struct Sample
{
	const Path* path;
	const Exit* exit;
};

struct Accumulator
{
	size_t probe;
	uint64_t seed, steps = 0;
	double mass = 0, launchMass = 0;
};

// Join a query's local walk to a shared suffix. Read each frame at its
// own remaining time, including when the clock expires inside the probe.
void Evaluate(const Sample& sample, const std::vector<Step>& local, const Problem& problem,
              const std::vector<double>& times, const PDESampler& interior, std::vector<double>& values)
{
	size_t frame = 1;
	double elapsed = 0;
	auto consume = [&](const std::vector<Step>& steps, size_t first) {
		for (size_t i = first; i < steps.size() && frame < times.size(); ++i)
		{
			const auto& step = steps[i];
			const double end = elapsed + step.duration;
			while (frame < times.size() && times[frame] < end)
			{
				values[frame] = step.Initial(problem, times[frame] - elapsed, interior);
				++frame;
			}
			elapsed = end;
		}
	};
	consume(local, 0);
	consume(sample.path->steps, sample.exit->firstStep);
	for (; frame < times.size(); ++frame)
		values[frame] = problem.boundary(sample.path->foot, times[frame] - elapsed);
}
} // namespace

void HeatWalk::SolveProbes(const BVH& mesh, const Problem& problem, const Options& options,
                           const std::vector<Vector3d>& points, std::vector<PDEProbes::Query>& interior,
                           const std::vector<double>& times, PDESolver::HeatResult& result)
{
	const Grid grid(points, interior, [](const Vector3d& p, double r) { return Probe{p, r}; });
	const auto& probes = grid.GetProbes();
	PDESampler seeder(options.sampling.seed);
	std::vector<Accumulator> sums;
	for (const auto& q : interior)
		sums.push_back({grid.FindProbe(points[q.id]), seeder.NextSeed()});

	// Bound path storage independently of the number of launches. Group
	// samples in a fixed order, then let each worker own a query's sums.
	const uint64_t launches = uint64_t(probes.size()) * options.sampling.walks;
	uint64_t reused = 0;
	constexpr size_t BATCH = 4096;
	for (uint64_t first = 0; first < launches; first += BATCH)
	{
		const size_t count = std::min<uint64_t>(BATCH, launches - first);
		std::vector<Path> paths(count);
		std::vector<uint64_t> seeds(count);
		for (auto& seed : seeds)
			seed = seeder.NextSeed();
		PDEThreads::Run(count, options.workers, [&](size_t i) {
			PDESampler rng(seeds[i]);
			TracePath(grid, (first + i) % probes.size(), mesh, options, rng, paths[i]);
		});

		std::vector<std::vector<Sample>> samples(probes.size());
		for (const auto& path : paths)
		{
			result.steps += path.steps.size();
			samples[path.launch.probe].push_back({&path, &path.launch});
			if (path.reuse)
			{
				samples[path.reuse->probe].push_back({&path, &*path.reuse});
				++reused;
			}
		}

		PDEThreads::Run(interior.size(), options.workers, [&](size_t i) {
			auto& sum = sums[i];
			const size_t q = interior[i].id;
			const Probe& probe = probes[sum.probe];
			const Vector3d a = probe.GetLocalPosition(points[q]);
			PDESampler rng(sum.seed);
			std::vector<Step> local;
			std::vector<double> values(times.size());
			for (const auto& sample : samples[sum.probe])
			{
				const Exit& exit = *sample.exit;
				local.clear();
				Connect(probe, a, exit.n, options, rng, local, options.duration);
				sum.steps += local.size();
				Evaluate(sample, local, problem, times, PDESampler(rng.NextSeed()), values);
				// Divide out the incoming walk's exit density, then apply
				// the query's. Normalize both estimates after the last batch.
				const double weight = PoissonDensity(a, exit.n) * exit.invPdf;
				sum.mass += weight;
				const bool launch = exit.firstStep == 0;
				if (launch)
					sum.launchMass += weight;
				for (size_t f = 1; f < times.size(); ++f)
				{
					auto& frame = result.frames[f];
					frame.values[q] += weight * values[f];
					if (launch)
						frame.startsOnly[q] += weight * values[f];
				}
			}
			sum.seed = rng.NextSeed();
		});
	}

	for (size_t i = 0; i < interior.size(); ++i)
	{
		const size_t q = interior[i].id;
		result.steps += sums[i].steps;
		for (size_t f = 1; f < times.size(); ++f)
		{
			result.frames[f].values[q] /= sums[i].mass;
			result.frames[f].startsOnly[q] /= sums[i].launchMass;
		}
	}
	for (size_t f = 0; f < times.size(); ++f)
	{
		auto& frame = result.frames[f];
		frame.probes = probes.size();
		if (f > 0)
		{
			frame.paths = launches;
			frame.reused = reused;
		}
	}
}
