#include "PDESolver.h"
#include "PDEKernel.h"
#include "PDEProbes.h"
#include "PDESampler.h"
#include "PDEThreads.h"
#include <stdexcept>

namespace
{
using Problem = PDESolver::Problem;
using Options = PDESolver::Options;
using Result = PDESolver::Result;

// Extend steady reconstruction beyond the placement radius to blend probes.
constexpr double READ_RATIO = 0.90;
using PDEProbes::Query;

inline double LengthSquared(const Vector3d& x)
{
	return glm::dot(x, x);
}

// A sphere in diffusion coordinates is an ellipsoid in world coordinates.
// Its longest axis is the BVH distance, so it stays inside the same mesh.
// Factoring out exp(dot(tilt, x)) removes the first derivative and adds screening.
struct Equation
{
	Vector3d scale, tilt;
	double source, screening, k;

	explicit Equation(const Problem& p)
	{
		for (int i = 0; i < 3; ++i)
			if (!std::isfinite(p.diffusion[i]) || p.diffusion[i] <= 0 || !std::isfinite(p.drift[i]))
				throw std::invalid_argument("Use positive diffusion and finite drift components.");
		if (!std::isfinite(p.absorption) || p.absorption < 0)
			throw std::invalid_argument("Absorption must be finite and nonnegative.");
		if (p.source != 0 && p.drift != Vector3d(0))
			throw std::invalid_argument("Advection requires a zero source.");

		const double largest = std::max({p.diffusion.x, p.diffusion.y, p.diffusion.z});
		scale = glm::sqrt(p.diffusion / largest);
		tilt = 0.5 * p.drift / p.diffusion;
		source = p.source / largest;
		screening = (p.absorption + 0.5 * glm::dot(tilt, p.drift)) / largest;
		k = std::sqrt(screening);
		if (!std::isfinite(k) || !std::isfinite(source) || std::min({scale.x, scale.y, scale.z}) <= 0)
			throw std::invalid_argument("PDE coefficients are outside the numerical range.");
	}
};

// A path prefix is either accumulated Poisson source or log transmission.
// Subtract it at each reused exit to keep only the part of the walk ahead.
struct Walk
{
	double boundary, total;

	double Payoff(const Equation& eq, double prefix = 0) const
	{
		if (eq.screening == 0)
			return (total + boundary) - prefix;
		const double logWeight = total - prefix;
		const double weighted = std::exp(logWeight) * boundary;
		if (eq.source == 0)
			return weighted;
		// For constant forcing the equilibrium value is source/screening.
		// expm1 preserves the small difference as absorption tends to zero.
		return weighted - eq.source * (std::expm1(logWeight) / eq.screening);
	}
};

// The degree-2 spherical harmonic addition formula for a local query s
// and unit exit n is 1 + 3(s.n) + (5/2)(3(s.n)^2 - |s|^2).
// Accumulating its moments makes evaluation independent of the walk count.
struct Moments
{
	double mass = 0;
	Vector3d linear{0};
	Matrix3x3d quadratic{0};

	void Add(const Vector3d& n, double weight)
	{
		mass += weight;
		linear += weight * n;
		quadratic += glm::outerProduct(n, n) * weight;
	}
	double GetHigherMoments(const Vector3d& s, const Vector3d& modes) const
	{
		return modes[1] * 3 * glm::dot(linear, s) +
		       modes[2] * 2.5 * (3 * glm::dot(s, quadratic * s) - LengthSquared(s) * mass);
	}
};

struct Cache
{
	Moments value, weight;
	void Add(const Vector3d& n, double invPdf, double payoff)
	{
		value.Add(n, invPdf * payoff);
		weight.Add(n, invPdf);
	}
	double Evaluate(const Vector3d& s, const Vector3d& modes) const
	{
		// Self-normalize the constant term. Subtract it before reconstructing
		// higher modes so that even a sparsely sampled constant stays flat.
		const double mean = value.mass / weight.mass;
		return modes[0] * mean +
		       (value.GetHigherMoments(s, modes) - mean * weight.GetHigherMoments(s, modes)) / weight.mass;
	}
};

// Both caches see the same launches. The second also includes intermediate exits.
struct Probe
{
	Vector3d center;
	double radius;
	Vector3d axes, tilt;
	double z2;
	Cache starts{}, all{};
	Vector3d GetLocalPosition(const Vector3d& p) const { return (p - center) / axes; }
	void Add(const Vector3d& n, double invPdf, double payoff, bool launch)
	{
		// Cache the transformed field relative to this probe's center.
		const double value = payoff * std::exp(-glm::dot(tilt, n));
		if (launch)
			starts.Add(n, invPdf, value);
		all.Add(n, invPdf, value);
	}
};

using ProbeGrid = PDEProbes::Grid<Probe>;

// Project queries in the epsilon shell immediately. Their answers stay in
// place when the interior queries are reordered for probe placement.
std::vector<Query> ClassifyQueries(const BVH& mesh, const Problem& problem, const std::vector<Vector3d>& points,
                                   const Options& options, Result& result)
{
	if (!problem.boundary || !std::isfinite(problem.source) || options.walks < 1 ||
	    !std::isfinite(options.epsilon) || options.epsilon <= 0)
		throw std::invalid_argument("Invalid PDE problem, walk budget or epsilon");

	result.values.resize(points.size());
	std::vector<Query> interior;
	for (size_t i = 0; i < points.size(); ++i)
	{
		const auto& p = points[i];
		if (!std::isfinite(LengthSquared(p)))
			throw std::invalid_argument("Non-finite query");
		Vector3d foot;
		const double r = mesh.ClosestPoint(p, foot);
		if (r <= options.epsilon)
			result.values[i] = problem.boundary(foot);
		else if (!mesh.Contains(p))
			throw std::invalid_argument("Query outside PDE domain");
		else
			interior.push_back({i, r});
	}

	if (options.method == PDESolver::WALK_ON_PROBES)
		result.startsOnly = result.values;
	return interior;
}

// Each probe stores only boundary moments. Add the exact constant-source
// term at the query before blending the overlapping probe estimates.
void Reconstruct(const ProbeGrid& grid, const Equation& eq, const std::vector<Vector3d>& points,
                 const std::vector<Query>& interior, Result& result, unsigned workers)
{
	result.probes = grid.GetProbes().size();
	PDEThreads::Run(interior.size(), workers, [&](size_t index) {
		const auto& q = interior[index];
		double weight = 0, starts = 0, all = 0;
		for (size_t i : grid.GetCandidates(points[q.id]))
		{
			const auto& b = grid.GetProbes()[i];
			const Vector3d s = b.GetLocalPosition(points[q.id]);
			const double t = 1 - glm::length(s) / READ_RATIO;
			if (t <= 0)
				continue;
			// Smoothstep fades the contribution to zero at the blending radius.
			const double w = t * t * (3 - 2 * t);
			const double r2 = LengthSquared(s);
			Vector3d modes(1);
			double localSource = eq.source * b.radius * b.radius * (1 - r2) / 6;
			if (eq.screening > 0)
			{
				// Each harmonic degree has its own screened radial factor.
				const double loss = PDEKernel::RadialLoss(0, b.z2, r2);
				localSource = eq.source * (loss / eq.screening);
				modes = {1 - loss, 1 - PDEKernel::RadialLoss(1, b.z2, r2),
				         1 - PDEKernel::RadialLoss(2, b.z2, r2)};
				modes *= std::exp(glm::dot(b.tilt, s));
			}
			starts += w * (b.starts.Evaluate(s, modes) + localSource);
			all += w * (b.all.Evaluate(s, modes) + localSource);
			weight += w;
		}
		if (weight <= 0)
			throw std::logic_error("Probe coverage failure");
		result.startsOnly[q.id] = starts / weight;
		result.values[q.id] = all / weight;
	});
}

constexpr int MAX_STEPS = 10000;

struct Deposit
{
	size_t id;
	Vector3d direction;
	double invPdf, prefix;
};

// A centered exit is uniform. Inside a probe, sample the off-center exit
// law and record its inverse density so other queries can reuse the exit.
Walk TraceWalk(Vector3d p, const BVH& mesh, const Problem& problem, const Equation& eq, double eps,
               PDESampler& rng, const ProbeGrid* pGrid, std::vector<Deposit>& path)
{
	path.clear();
	double prefix = 0;
	for (int step = 0; step < MAX_STEPS; ++step)
	{
		Vector3d foot;
		const double r = mesh.ClosestPoint(p, foot);
		if (r <= eps)
			return {problem.boundary(foot), prefix};
		if (pGrid)
		{
			const size_t i = pGrid->FindProbe(p);
			if (i < pGrid->GetProbes().size())
			{
				const auto& b = pGrid->GetProbes()[i];
				const Vector3d a = b.GetLocalPosition(p), n = rng.SampleExit(a);
				const double d = glm::length(n - a);
				const double invPdf = d * d * d / (1 - LengthSquared(a));
				if (eq.screening > 0)
					prefix += PDEKernel::LogExitWeight(b.z2, a, n, invPdf) + glm::dot(b.tilt, a - n);
				else
					prefix += eq.source * b.radius * b.radius * (1 - LengthSquared(a)) / 6;
				path.push_back({i, n, invPdf, prefix});
				p = b.center + n * b.axes;
				continue;
			}
		}
		// Centered WoS is also the fallback outside probe coverage.
		const Vector3d stepVector = r * eq.scale * rng.UniformSampleSphere();
		if (eq.screening > 0)
			prefix += PDEKernel::LogCenterWeight(eq.k * r) - glm::dot(eq.tilt, stepVector);
		else
			prefix += eq.source * r * r / 6;
		p += stepVector;
	}
	throw std::runtime_error("A walk reached the step limit. Check the mesh and epsilon.");
}

} // namespace

PDESolver::Result PDESolver::Solve(const Problem& problem, const std::vector<Vector3d>& points,
                                   const Options& options, unsigned workers) const
{
	if (!workers)
		throw std::invalid_argument("Use at least one CPU worker.");
	if (options.method != WALK_ON_SPHERES && options.method != WALK_ON_PROBES)
		throw std::invalid_argument("Choose WoS or WoP for steady problems.");
	Result result;
	const Equation eq(problem);
	auto interior = ClassifyQueries(mBVH, problem, points, options, result);

	// Assign random streams in input order so the scheduling of pixels and
	// paths cannot affect the solution.
	PDESampler seeder(options.seed);
	if (options.method == PDESolver::WALK_ON_SPHERES)
	{
		std::vector<uint64_t> seeds(interior.size());
		for (auto& seed : seeds)
			seed = seeder.NextSeed();
		PDEThreads::Run(interior.size(), workers, [&](size_t index) {
			const auto& q = interior[index];
			PDESampler rng(seeds[index]);
			std::vector<Deposit> path;
			double total = 0;
			for (int i = 0; i < options.walks; ++i)
				total += TraceWalk(points[q.id], mBVH, problem, eq, options.epsilon, rng, nullptr, path).Payoff(eq);
			result.values[q.id] = total / options.walks;
		});
		result.paths = uint64_t(interior.size()) * options.walks;
		return result;
	}

	if (interior.empty())
		return result;
	ProbeGrid grid(points, interior, [&](const Vector3d& p, double radius) {
		// Bound the argument of the screened radial series on every probe.
		if (eq.k > 0)
			radius = std::min(radius, 2 / eq.k);
		const Vector3d axes = radius * eq.scale;
		return Probe{p, radius, axes, eq.tilt * axes, eq.screening * radius * radius};
	});

	// A single path can contribute to several probes. Trace it into a private
	// slot, then update the shared moments in launch order after all threads
	// finish the batch. This bounds storage even for large walk budgets.
	struct Launch
	{
		uint64_t seed;
		Vector3d direction;
		Walk walk;
		std::vector<Deposit> path;
	};
	constexpr size_t BATCH = 8192;
	auto& probes = grid.GetProbes();
	result.paths = uint64_t(probes.size()) * options.walks;
	std::vector<Launch> launches(std::min<uint64_t>(BATCH, result.paths));
	for (uint64_t first = 0; first < result.paths; first += BATCH)
	{
		const size_t count = std::min<uint64_t>(BATCH, result.paths - first);
		for (size_t i = 0; i < count; ++i)
			launches[i].seed = seeder.NextSeed();
		PDEThreads::Run(count, workers, [&](size_t i) {
			auto& launch = launches[i];
			const auto& b = probes[(first + i) / options.walks];
			PDESampler rng(launch.seed);
			launch.direction = rng.UniformSampleSphere();
			launch.walk = TraceWalk(b.center + b.axes * launch.direction, mBVH, problem, eq,
			                        options.epsilon, rng, &grid, launch.path);
		});

		for (size_t i = 0; i < count; ++i)
		{
			const auto& launch = launches[i];
			auto& b = probes[(first + i) / options.walks];
			b.Add(launch.direction, 1, launch.walk.Payoff(eq), true);
			for (const auto& d : launch.path)
				probes[d.id].Add(d.direction, d.invPdf, launch.walk.Payoff(eq, d.prefix), false);
			result.reused += launch.path.size();
		}
	}

	Reconstruct(grid, eq, points, interior, result, workers);
	return result;
}

PDESlice PDESolver::MakeSlice(int size, double x) const
{
	const AABB bounds = mBVH.GetBounds();
	const Vector3d lo(bounds.min), hi(bounds.max), extent = hi - lo;
	if (size < 2 || size > 2048 || !(x > lo.x && x < hi.x))
		throw std::invalid_argument("Invalid slice size or X coordinate");
	const double span = std::max(extent.y, extent.z);
	PDESlice slice{size, (lo + hi) * 0.5, 1.05 * span / size, {}, {}};
	slice.center.x = x;
	for (int row = 0; row < size; ++row)
		for (int col = 0; col < size; ++col)
		{
			const Vector3d p = slice.GetPoint(row, col);
			if (!mBVH.Contains(p))
				continue;
			slice.points.push_back(p);
			slice.pixels.push_back(row * size + col);
		}
	if (slice.points.empty())
		throw std::runtime_error("No interior pixels. Try another slice X or a larger image size.");
	return slice;
}
