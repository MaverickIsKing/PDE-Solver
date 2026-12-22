#include "PDESolver.h"
#include "PDEKernel.h"
#include "PDEProbes.h"
#include "PDESampler.h"
#include "PDEThreads.h"
#include <optional>
#include <stdexcept>

namespace
{
using Problem = PDESolver::VariableProblem;
using Probe = PDEProbes::Sphere;
using Grid = PDEProbes::Grid<Probe>;
using PDEProbes::PoissonDensity;

// Sawhney et al. (2022), change of unknown U = sqrt(alpha) * u.
// (-Delta + q) U = F. This implementation supports 0 <= q <= Q.
struct Medium
{
	double root, q, F;
};

Medium Evaluate(const Problem& problem, const Vector3d& p)
{
	const auto c = problem.coefficients(p);
	if (!(c.root > 0 && std::isfinite(c.root)))
		throw std::invalid_argument("sqrt(alpha) must be finite and positive.");
	const double q = (c.absorption / c.root + c.laplacian) / c.root;
	const double F = c.source / c.root;
	if (!(q >= 0 && q <= problem.majorant * (1 + 1e-12) && std::isfinite(q) && std::isfinite(F)))
		throw std::invalid_argument("Non-finite source or effective absorption outside [0, majorant].");
	return {c.root, std::min(q, problem.majorant), F};
}

double Boundary(const Problem& problem, const Vector3d& p)
{
	const double g = problem.boundary(p);
	if (!std::isfinite(g))
		throw std::invalid_argument("Non-finite boundary value.");
	return Evaluate(problem, p).root * g;
}

// With x = sqrt(Q) R, the boundary probability is x/sinh(x). The
// remaining mass is Q times the screened Green function inside the ball.
// Return a radius in units of R, or 1 for a boundary step.
double SampleRadius(double x, PDESampler& rng)
{
	if (rng.Random01() >= -std::expm1(PDEKernel::LogCenterWeight(x)))
		return 1;
	if (x < 3)
	{
		// For small x use the unscreened radial law 6r(1-r), the median
		// of three uniforms. Rejection gives density ~ r sinh(x(1-r)).
		for (;;)
		{
			const double a = rng.Random01(), b = rng.Random01();
			const double r = std::clamp(rng.Random01(), std::min(a, b), std::max(a, b));
			if (rng.Random01() * (1 - r) * std::sinh(x) < std::sinh(x * (1 - r)))
				return r;
		}
	}
	// For larger x sample z = xr from z exp(-z) and correct for the wall.
	for (;;)
	{
		const double z = -std::log1p(-rng.Random01()) - std::log1p(-rng.Random01());
		if (z < x && rng.Random01() < -std::expm1(-2 * (x - z)))
			return z / x;
	}
}

// Affine transport lets a prefix be detached from a reusable continuation
// even when an interior event has driven its throughput to zero.
struct Transfer
{
	double source = 0, weight = 1;
	uint64_t events = 0;

	void Scatter(const Problem& problem, const Vector3d& p)
	{
		const auto m = Evaluate(problem, p);
		source += weight * (m.F / problem.majorant);
		weight *= 1 - m.q / problem.majorant;
		++events;
	}

	double Apply(double value) const { return source + weight * value; }
};

// As in HeatProbes, condition the walk on leaving through n. The Poisson
// kernel is harmonic, so the distribution of each substep's radius stays
// the same. Only its direction needs conditioning, even for volume events.
void Connect(const Problem& problem, const Probe& probe, Vector3d a, const Vector3d& n,
             double epsilon, PDESampler& rng, Transfer& path)
{
	const double tolerance = std::clamp(epsilon / probe.radius, 1e-9, 1e-3);
	const double scale = std::sqrt(problem.majorant) * probe.radius;
	for (int jump = 0; jump < 10000; ++jump)
	{
		const double distance = glm::length(n - a);
		if (distance <= tolerance || path.weight == 0)
			return;
		const double r = std::min(0.98 * (1 - glm::length(a)), 0.65 * distance);
		if (!(r > 0))
			throw std::runtime_error("Lost precision in a volume probe.");
		const double fraction = SampleRadius(scale * r, rng);
		const double step = r * fraction;
		a += step * rng.SampleProbeDirection(a, step, n);
		if (fraction < 1)
			path.Scatter(problem, probe.World(a));
	}
	throw std::runtime_error("A volume probe connection reached the step limit.");
}

struct Sample
{
	size_t probe;
	Vector3d n;
	double invPdf, value;
	bool launch;
};

struct Path
{
	Sample start{};
	std::optional<Sample> reuse;
	uint64_t events = 0;
};

// A direct WoS query starts at p. A WoP path starts on a fixed sphere and
// may record one additional visit before tracing the independent suffix.
void Trace(const BVH& mesh, const Problem& problem, double epsilon, Vector3d p, PDESampler& rng,
           Path& path, const Grid* grid = nullptr)
{
	const double k = std::sqrt(problem.majorant);
	Transfer prefix, tail;
	for (int jump = 0; jump < 10000; ++jump)
	{
		Vector3d foot;
		const double r = mesh.ClosestPoint(p, foot);
		if (r <= epsilon || tail.weight == 0)
		{
			const double value = tail.weight == 0 ? tail.source : tail.Apply(Boundary(problem, foot));
			if (path.reuse)
				path.reuse->value = value;
			path.start.value = prefix.Apply(value);
			path.events = prefix.events + tail.events;
			return;
		}
		if (grid && !path.reuse)
		{
			const size_t next = grid->FindProbe(p);
			if (next < grid->GetProbes().size() && next != path.start.probe)
			{
				const Probe& b = grid->GetProbes()[next];
				const Vector3d a = b.GetLocalPosition(p), n = rng.SampleExit(a);
				prefix = tail;
				Connect(problem, b, a, n, epsilon, rng, prefix);
				path.reuse = Sample{next, n, 1 / PoissonDensity(a, n), 0, false};
				tail = {};
				p = b.World(n);
				continue;
			}
		}
		const double fraction = SampleRadius(k * r, rng);
		p += (r * fraction) * rng.UniformSampleSphere();
		if (fraction < 1)
			tail.Scatter(problem, p);
	}
	throw std::runtime_error("Volume walk reached the step limit. Check the majorant and epsilon.");
}

struct Accumulator
{
	uint64_t seed, events = 0;
	size_t probe = 0;
	double root, mass = 0, launchMass = 0;
};
} // namespace

PDESolver::Result PDESolver::SolveVariable(const VariableProblem& problem, const std::vector<Vector3d>& points,
                                           const Options& options, unsigned workers) const
{
	if (!problem.coefficients || !problem.boundary || !(problem.majorant > 0 && std::isfinite(problem.majorant)) ||
	    (options.method != WALK_ON_PROBES && options.method != WALK_ON_SPHERES) || options.walks < 1 ||
	    !workers || !(options.epsilon > 0 && std::isfinite(options.epsilon)))
		throw std::invalid_argument("Invalid variable-coefficient problem or walk settings.");

	Result result;
	result.values.resize(points.size());
	std::vector<PDEProbes::Query> interior;
	for (size_t i = 0; i < points.size(); ++i)
	{
		const auto& p = points[i];
		if (!std::isfinite(glm::dot(p, p)))
			throw std::invalid_argument("Non-finite query.");
		Vector3d foot;
		const double r = mBVH.ClosestPoint(p, foot);
		if (r <= options.epsilon)
			result.values[i] = Boundary(problem, foot) / Evaluate(problem, p).root;
		else if (!mBVH.Contains(p))
			throw std::invalid_argument("Query outside PDE domain.");
		else
			interior.push_back({i, r});
	}
	if (options.method == WALK_ON_PROBES)
		result.startsOnly = result.values;
	if (interior.empty())
		return result;

	PDESampler seeder(options.seed);
	std::vector<Accumulator> sums(interior.size());
	if (options.method == WALK_ON_SPHERES)
	{
		for (auto& s : sums) s.seed = seeder.NextSeed();
		PDEThreads::Run(interior.size(), workers, [&](size_t i) {
			const size_t q = interior[i].id;
			const double root = Evaluate(problem, points[q]).root;
			PDESampler rng(sums[i].seed);
			for (int j = 0; j < options.walks; ++j)
			{
				Path path;
				Trace(mBVH, problem, options.epsilon, points[q], rng, path);
				result.values[q] += path.start.value;
				sums[i].events += path.events;
			}
			result.values[q] /= root * options.walks;
		});
		result.paths = uint64_t(interior.size()) * options.walks;
		for (const auto& s : sums) result.volumeEvents += s.events;
		return result;
	}

	const Grid grid(points, interior, [](const Vector3d& p, double r) { return Probe{p, r}; });
	const auto& probes = grid.GetProbes();
	result.probes = probes.size();
	result.paths = uint64_t(probes.size()) * options.walks;
	for (size_t i = 0; i < interior.size(); ++i)
	{
		const auto& p = points[interior[i].id];
		sums[i] = {seeder.NextSeed(), 0, grid.FindProbe(p), Evaluate(problem, p).root};
	}

	// Reduce paths in a deterministic order. Batching bounds storage even
	// when solving at every center of a large collection of Gaussians.
	constexpr size_t BATCH = 16384;
	for (uint64_t first = 0; first < result.paths; first += BATCH)
	{
		const size_t count = std::min<uint64_t>(BATCH, result.paths - first);
		std::vector<Path> paths(count);
		std::vector<uint64_t> seeds(count);
		for (auto& seed : seeds) seed = seeder.NextSeed();
		PDEThreads::Run(count, workers, [&](size_t i) {
			PDESampler rng(seeds[i]);
			const size_t id = (first + i) % probes.size();
			auto& path = paths[i];
			path.start = {id, rng.UniformSampleSphere(), 1, 0, true};
			Trace(mBVH, problem, options.epsilon, probes[id].World(path.start.n), rng, path, &grid);
		});

		std::vector<std::vector<Sample>> samples(probes.size());
		for (const auto& path : paths)
		{
			result.volumeEvents += path.events;
			samples[path.start.probe].push_back(path.start);
			if (path.reuse)
			{
				samples[path.reuse->probe].push_back(*path.reuse);
				++result.reused;
			}
		}
		PDEThreads::Run(interior.size(), workers, [&](size_t i) {
			auto& s = sums[i];
			const size_t q = interior[i].id;
			const Probe& b = probes[s.probe];
			const Vector3d a = b.GetLocalPosition(points[q]);
			PDESampler rng(s.seed);
			for (const auto& sample : samples[s.probe])
			{
				Transfer local;
				Connect(problem, b, a, sample.n, options.epsilon, rng, local);
				s.events += local.events;
				const double w = PoissonDensity(a, sample.n) * sample.invPdf;
				const double value = w * local.Apply(sample.value);
				result.values[q] += value;
				s.mass += w;
				if (sample.launch)
				{
					result.startsOnly[q] += value;
					s.launchMass += w;
				}
			}
			s.seed = rng.NextSeed();
		});
	}
	for (size_t i = 0; i < interior.size(); ++i)
	{
		const auto& s = sums[i];
		const size_t q = interior[i].id;
		result.values[q] /= s.root * s.mass;
		result.startsOnly[q] /= s.root * s.launchMass;
		result.volumeEvents += s.events;
	}
	return result;
}
