#include "PDESolver.h"
#include "PDESampler.h"
#include <stdexcept>

namespace
{
using Problem = PDESolver::Problem;
using Options = PDESolver::Options;
using Result = PDESolver::Result;

// Walks may enter the inner 60% of a probe. Blend estimates out to 90%
// so that nearby probes overlap without evaluating at the singular surface.
constexpr double WALK_RATIO = 0.60, READ_RATIO = 0.90;
struct Query
{
	size_t id;
	double distance;
};

inline double LengthSquared(const Vector3d& x)
{
	return glm::dot(x, x);
}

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
	double GetHigherMoments(const Vector3d& s) const
	{
		return 3 * glm::dot(linear, s) + 2.5 * (3 * glm::dot(s, quadratic * s) - LengthSquared(s) * mass);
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
	double Evaluate(const Vector3d& s) const
	{
		// Self-normalize the constant term. Subtract it before reconstructing
		// higher modes so that even a sparsely sampled constant stays flat.
		const double mean = value.mass / weight.mass;
		return mean + (value.GetHigherMoments(s) - mean * weight.GetHigherMoments(s)) / weight.mass;
	}
};

// Both caches see the same launches. The second also includes intermediate exits.
struct Probe
{
	Vector3d center;
	double radius;
	Cache starts{}, all{};
	Vector3d GetLocalPosition(const Vector3d& p) const { return (p - center) / radius; }
};

// Bin probe projections in the yz plane for the slice. Each bin stores
// a superset of candidates. The final containment test always uses xyz.
class ProbeGrid
{
private:
	static constexpr int GRID_SIZE = 48;
	std::vector<std::vector<size_t>> mBins{GRID_SIZE * GRID_SIZE};
	Vector3d mLow, mScale;
	int GetCell(double x, int axis) const
	{
		return int(std::clamp((x - mLow[axis]) * mScale[axis], 0.0, double(GRID_SIZE - 1)));
	}

	std::vector<Probe> mProbes;

public:
	explicit ProbeGrid(const std::vector<Vector3d>& points)
	{
		mLow = points.front();
		Vector3d high = mLow;
		for (const auto& p : points)
		{
			mLow = glm::min(mLow, p);
			high = glm::max(high, p);
		}
		for (int k = 0; k < 3; ++k)
			mScale[k] = high[k] > mLow[k] ? GRID_SIZE / (high[k] - mLow[k]) : 0;
	}
	const std::vector<Probe>& GetProbes() const { return mProbes; }
	std::vector<Probe>& GetProbes() { return mProbes; }

	const std::vector<size_t>& GetCandidates(const Vector3d& p) const
	{
		return mBins[GetCell(p.y, 1) * GRID_SIZE + GetCell(p.z, 2)];
	}
	void Insert(const Vector3d& p, double radius)
	{
		for (int y = GetCell(p.y - radius, 1); y <= GetCell(p.y + radius, 1); ++y)
			for (int z = GetCell(p.z - radius, 2); z <= GetCell(p.z + radius, 2); ++z)
				mBins[y * GRID_SIZE + z].push_back(mProbes.size());
		mProbes.push_back({p, radius});
	}
	size_t FindProbe(const Vector3d& p) const
	{
		size_t id = mProbes.size();
		double best = WALK_RATIO * WALK_RATIO;
		for (size_t i : GetCandidates(p))
		{
			const double d2 = LengthSquared(mProbes[i].GetLocalPosition(p));
			if (d2 < best)
			{
				id = i;
				best = d2;
			}
		}
		return id;
	}
};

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

ProbeGrid PlaceProbes(const std::vector<Vector3d>& points, std::vector<Query>& interior)
{
	// Use the largest inscribed probes first. A small inset keeps launches
	// away from exact tangencies with the physical boundary.
	std::stable_sort(interior.begin(), interior.end(),
	                 [](const Query& a, const Query& b) { return a.distance > b.distance; });
	ProbeGrid grid(points);
	for (const auto& q : interior)
		if (grid.FindProbe(points[q.id]) == grid.GetProbes().size())
			grid.Insert(points[q.id], 0.99 * q.distance);
	return grid;
}

// Each probe stores only boundary moments. Add the exact constant-source
// term at the query before blending the overlapping probe estimates.
void Reconstruct(const ProbeGrid& grid, const Problem& problem, const std::vector<Vector3d>& points,
                 const std::vector<Query>& interior, Result& result)
{
	result.probes = grid.GetProbes().size();
	for (const auto& q : interior)
	{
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
			const double localSource = problem.source * b.radius * b.radius * (1 - LengthSquared(s)) / 6;
			starts += w * (b.starts.Evaluate(s) + localSource);
			all += w * (b.all.Evaluate(s) + localSource);
			weight += w;
		}
		if (weight <= 0)
			throw std::logic_error("Probe coverage failure");
		result.startsOnly[q.id] = starts / weight;
		result.values[q.id] = all / weight;
	}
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
double TraceWalk(Vector3d p, const BVH& mesh, const Problem& problem, double eps, PDESampler& rng,
                 const ProbeGrid* pGrid, std::vector<Deposit>& path)
{
	path.clear();
	double prefix = 0;
	for (int step = 0; step < MAX_STEPS; ++step)
	{
		Vector3d foot;
		const double r = mesh.ClosestPoint(p, foot);
		if (r <= eps)
			return prefix + problem.boundary(foot);
		if (pGrid)
		{
			const size_t i = pGrid->FindProbe(p);
			if (i < pGrid->GetProbes().size())
			{
				const auto& b = pGrid->GetProbes()[i];
				const Vector3d a = b.GetLocalPosition(p), n = rng.SampleExit(a);
				const double d = glm::length(n - a);
				// For -Delta u = f, the local zero-boundary solution is
				// f*(R^2-|p-c|^2)/6. The sampled exit has its own new suffix.
				prefix += problem.source * b.radius * b.radius * (1 - LengthSquared(a)) / 6;
				path.push_back({i, n, d * d * d / (1 - LengthSquared(a)), prefix});
				p = b.center + n * b.radius;
				continue;
			}
		}
		// Centered WoS is also the fallback outside probe coverage.
		prefix += problem.source * r * r / 6;
		p += r * rng.UniformSampleSphere();
	}
	throw std::runtime_error("A walk reached the step limit. Check the mesh and epsilon.");
}

} // namespace

PDESolver::Result PDESolver::Solve(const Problem& problem, const std::vector<Vector3d>& points,
                                   const Options& options) const
{
	Result result;
	auto interior = ClassifyQueries(mBVH, problem, points, options, result);

	PDESampler rng(options.seed);
	std::vector<Deposit> path;
	if (options.method == PDESolver::WALK_ON_SPHERES)
	{
		for (const auto& q : interior)
		{
			double total = 0;
			for (int i = 0; i < options.walks; ++i)
				total += TraceWalk(points[q.id], mBVH, problem, options.epsilon, rng, nullptr, path);
			result.values[q.id] = total / options.walks;
			result.paths += options.walks;
		}
		return result;
	}

	if (interior.empty())
		return result;
	auto grid = PlaceProbes(points, interior);

	for (auto& b : grid.GetProbes())
	{
		for (int j = 0; j < options.walks; ++j)
		{
			// Starting on the probe surface gives the launch sample unit weight.
			const Vector3d n = rng.UniformSampleSphere();
			const double payoff =
			    TraceWalk(b.center + b.radius * n, mBVH, problem, options.epsilon, rng, &grid, path);
			b.starts.Add(n, 1, payoff);
			b.all.Add(n, 1, payoff);
			++result.paths;
			// A deposit estimates u at the exit. Remove all source terms
			// collected before that exit. For Laplace every prefix is zero.
			for (const auto& d : path)
				grid.GetProbes()[d.id].all.Add(d.direction, d.invPdf, payoff - d.prefix);
			result.reused += path.size();
		}
	}

	Reconstruct(grid, problem, points, interior, result);
	return result;
}
