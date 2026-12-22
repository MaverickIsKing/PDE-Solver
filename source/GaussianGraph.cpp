#include "GaussianGraph.h"
#include "PDEThreads.h"
#include <numeric>
#include <stdexcept>

namespace
{
using Neighbor = std::pair<double, uint32_t>;
constexpr size_t CANDIDATES = 50, NEIGHBORS = 10;

// Balanced k-d tree over active centers. Euclidean search only shortlists
// candidates. The second pass measures distance in Gaussian coordinates.
class Nearest
{
	const std::vector<Vector3d>& mPositions;
	std::vector<uint32_t> mOrder;
	std::vector<int> mAxis;

	void Split(size_t begin, size_t end)
	{
		if (end <= begin)
			return;
		Vector3d lo(DBL_MAX), hi(-DBL_MAX);
		for (size_t i = begin; i < end; ++i)
		{
			lo = glm::min(lo, mPositions[mOrder[i]]);
			hi = glm::max(hi, mPositions[mOrder[i]]);
		}
		const auto extent = hi - lo;
		int axis = extent.y > extent.x ? 1 : 0;
		if (extent.z > extent[axis])
			axis = 2;
		const size_t mid = (begin + end) / 2;
		mAxis[mid] = axis;
		std::nth_element(mOrder.begin() + begin, mOrder.begin() + mid, mOrder.begin() + end,
		                 [&](uint32_t a, uint32_t b) {
			const double x = mPositions[a][axis], y = mPositions[b][axis];
			return x == y ? a < b : x < y;
		});
		Split(begin, mid);
		Split(mid + 1, end);
	}

	// Keep the 50 smallest (distance, original index) pairs. A closer
	// candidate replaces the root in one sift, with deterministic ties.
	static void Consider(Neighbor item, std::vector<Neighbor>& best)
	{
		if (best.size() < CANDIDATES)
		{
			best.push_back(item);
			if (best.size() == CANDIDATES) std::make_heap(best.begin(), best.end());
			return;
		}
		if (!(item < best.front())) return;
		size_t parent = 0;
		while (2 * parent + 1 < CANDIDATES)
		{
			size_t child = 2 * parent + 1;
			if (child + 1 < CANDIDATES && best[child] < best[child + 1]) ++child;
			if (!(item < best[child])) break;
			best[parent] = best[child];
			parent = child;
		}
		best[parent] = item;
	}

	void Search(uint32_t i, size_t begin, size_t end, std::vector<Neighbor>& best) const
	{
		// Scanning short leaves saves recursive calls. Candidate distances
		// and the pruning test still use the original double precision.
		if (end - begin <= 12)
		{
			for (size_t k = begin; k < end; ++k)
			{
				const uint32_t j = mOrder[k];
				const auto d = mPositions[i] - mPositions[j];
				if (i != j) Consider({glm::dot(d, d), j}, best);
			}
			return;
		}
		const size_t mid = (begin + end) / 2;
		const uint32_t j = mOrder[mid];
		const Vector3d d = mPositions[i] - mPositions[j];
		if (i != j) Consider({glm::dot(d, d), j}, best);
		const double split = d[mAxis[mid]];
		Search(i, split < 0 ? begin : mid + 1, split < 0 ? mid : end, best);
		if (best.size() < CANDIDATES || split * split <= best.front().first)
			Search(i, split < 0 ? mid + 1 : begin, split < 0 ? end : mid, best);
	}

public:
	const std::vector<uint32_t>& Order() const { return mOrder; }

	explicit Nearest(const std::vector<Vector3d>& p) : mPositions(p), mOrder(p.size()), mAxis(p.size())
	{
		std::iota(mOrder.begin(), mOrder.end(), 0u);
		Split(0, p.size());
	}
	std::vector<Neighbor> Find(uint32_t i) const
	{
		std::vector<Neighbor> best;
		best.reserve(CANDIDATES);
		Search(i, 0, mOrder.size(), best);
		return best;
	}
};

// Solve L y = d with L L^T = covariance. Then d^T covariance^-1 d = |y|^2.
// Regularize relative to scale to cope with thin or nearly planar splats.
double Distance(const Vector3d& d, Matrix3x3d c, double minVariance)
{
	const double eps = std::max(minVariance, 1e-10 * std::max({c[0][0], c[1][1], c[2][2]}));
	const double a = std::sqrt(c[0][0] + eps);
	const double b = c[0][1] / a, e = c[0][2] / a;
	const double f = std::sqrt(c[1][1] + eps - b * b);
	const double g = (c[1][2] - b * e) / f;
	const double h = std::sqrt(c[2][2] + eps - e * e - g * g);
	const double x = d.x / a, y = (d.y - b * x) / f, z = (d.z - e * x - g * y) / h;
	return x * x + y * y + z * z;
}

double Dot(const std::vector<double>& a, const std::vector<double>& b)
{
	return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}
} // namespace

GaussianGraph::GaussianGraph(const GaussianScene& scene, unsigned workers, Guidance guidance,
                             const std::vector<double>& confidence)
{
	if (!confidence.empty() && (guidance != Guidance::RESTORATION || confidence.size() != scene.splats.size() ||
	    !std::all_of(confidence.begin(), confidence.end(), [](double d) { return d > 0 && std::isfinite(d); })))
		throw std::invalid_argument("Expected a positive confidence for every color observation.");
	if (!workers) throw std::invalid_argument("Use at least one graph worker.");
	const double radius = scene.GetBounds().radius;
	std::vector<Vector3d> positions;
	std::vector<Matrix3x3d> sigma;
	std::vector<double> masses;
	for (size_t i = 0; i < scene.splats.size(); ++i)
	{
		const auto& g = scene.splats[i];
		if (!g.Active())
			continue;
		const double m = (g.opacity + 1e-8) * g.scale.x * g.scale.y * g.scale.z;
		if (!(m > 0 && std::isfinite(m) && g.conductivity > 0))
			throw std::invalid_argument("Invalid Gaussian mass or conductivity.");
		masses.push_back(m);
		mNodes.push_back({uint32_t(i), m, 0, {}});
		positions.emplace_back(g.center);
		sigma.push_back(g.Covariance());
	}
	std::sort(masses.begin(), masses.end());
	const double median = 0.5 * (masses[masses.size() / 2] + masses[(masses.size() - 1) / 2]);
	for (auto& node : mNodes)
		node.mass /= median;

	const Nearest tree(positions);
	std::vector<std::vector<Edge>> directed(mNodes.size());
	PDEThreads::RunRows<64>(mNodes.size(), workers, [&](size_t index) {
		const size_t i = tree.Order()[index];
		directed[i].reserve(NEIGHBORS);
		auto best = tree.Find(uint32_t(i));
		for (auto& candidate : best)
		{
			const auto j = candidate.second;
			candidate.first = Distance(positions[i] - positions[j], sigma[i] + sigma[j], 1e-12 * radius * radius);
		}
		const size_t keep = std::min(NEIGHBORS, best.size());
		std::partial_sort(best.begin(), best.begin() + keep, best.end());
		const auto& a = scene.splats[mNodes[i].splat];
		for (size_t k = 0; k < keep; ++k)
		{
			const auto [d2, j] = best[k];
			const auto& b = scene.splats[mNodes[j].splat];
			const Vector3d color = Vector3d(a.BaseColor()) - Vector3d(b.BaseColor());
			// GaussPDE Eq. 2, with optional scalar material conductivities
			// combined as two resistances in series. Both default to one.
			const double material = 2 / (1.0 / a.conductivity + 1.0 / b.conductivity);
			const double w = material * std::sqrt(double(a.opacity) * b.opacity) *
			    std::exp(-0.5 * d2 - 2 * glm::dot(color, color) - std::max(a.boundary, b.boundary));
			if (w >= 1e-8)
				directed[i].push_back({j, w});
		}
	});

	// Form (W + W^T)/2 and prune after summing both directed contributions.
	std::vector<size_t> incoming(mNodes.size());
	for (const auto& row : directed)
		for (const auto& e : row) ++incoming[e.to];
	for (size_t i = 0; i < mNodes.size(); ++i)
		mNodes[i].edges.reserve(directed[i].size() + incoming[i]);
	for (uint32_t i = 0; i < mNodes.size(); ++i)
		for (const auto& edge : directed[i])
		{
			mNodes[i].edges.push_back({edge.to, edge.weight * 0.5});
			mNodes[edge.to].edges.push_back({i, edge.weight * 0.5});
		}
	PDEThreads::RunRows<64>(mNodes.size(), workers, [&](size_t i) {
		auto& node = mNodes[i];
		auto& edges = node.edges;
		std::sort(edges.begin(), edges.end(), [](Edge a, Edge b) { return a.to < b.to; });
		size_t n = 0;
		for (auto edge : edges)
		{
			if (n && edges[n - 1].to == edge.to)
				edges[n - 1].weight += edge.weight;
			else
				edges[n++] = edge;
		}
		edges.resize(n);
		edges.erase(std::remove_if(edges.begin(), edges.end(), [](Edge e) { return e.weight < 1e-8; }), edges.end());
		for (const auto& e : edges)
			node.degree += e.weight;
	});
	if (guidance == Guidance::RESTORATION)
	{
		// A noisy color alone is a poor indicator of an edge. Construct a
		// local guide from the observed samples only. Keep a quarter of the
		// center contribution so thin markings survive the neighborhood mean.
		std::vector<Vector3d> guide(mNodes.size());
		const auto rgb = [&](size_t i) { return Vector3d(scene.splats[mNodes[i].splat].BaseColor()); };
		PDEThreads::RunRows<64>(mNodes.size(), workers, [&](size_t i) {
			const auto center = rgb(i);
			Vector3d sum(0);
			double total = 0;
			for (auto edge : mNodes[i].edges)
			{
				const auto color = rgb(edge.to), diff = center - color;
				const double w = edge.weight * std::exp(-4 * glm::dot(diff, diff));
				sum += w * color;
				total += w;
			}
			guide[i] = total > 1e-7 ? 0.25 * center + sum * (0.75 / total) : center;
		});
		// Symmetric edge stopping. A distance of 0.22 in normalized RGB
		// halves the conductance. Rebuild the diagonal so L still kills constants.
		PDEThreads::RunRows<64>(mNodes.size(), workers, [&](size_t i) {
			auto& node = mNodes[i];
			// A calibrated color fit supplies per-splat observation support.
			// Ordinary RGB restoration uses equal fidelity. Neither depends
			// on the volume masses used by the physical heat equation.
			node.mass = confidence.empty() ? 1 : confidence[node.splat];
			node.degree = 0;
			for (auto& e : node.edges)
			{
				const auto d = guide[i] - guide[e.to];
				const double v = glm::dot(d, d) / (0.22 * 0.22);
				e.weight /= 1 + v * v * v;
				node.degree += e.weight;
			}
		});

		// Keep neighboring training samples together for both RGB solvers.
		// Preserve the splat ID and all weights, including the order of sums.
		if (!confidence.empty())
		{
			std::vector<uint32_t> index(mNodes.size());
			for (uint32_t i = 0; i < index.size(); ++i)
				index[tree.Order()[i]] = i;
			std::vector<Node> packed;
			packed.reserve(mNodes.size());
			for (auto old : tree.Order())
			{
				auto& node = packed.emplace_back(mNodes[old]);
				for (auto& e : node.edges)
					e.to = index[e.to];
			}
			mNodes.swap(packed);
		}
	}
}

// Solve (M + rate L) u = M previous by Jacobi-preconditioned conjugate
// gradients. This deterministic reference never supplies values to WoP.
std::vector<double> GaussianGraph::ImplicitStep(const std::vector<double>& previous, double rate) const
{
	const size_t n = mNodes.size();
	if (previous.size() != n || !(rate > 0 && std::isfinite(rate)) ||
	    !std::all_of(previous.begin(), previous.end(), [](double u) { return std::isfinite(u); }))
		throw std::invalid_argument("Invalid graph field or diffusion step.");
	const auto multiply = [&](const std::vector<double>& x, std::vector<double>& out) {
		for (size_t i = 0; i < n; ++i)
		{
			double lap = 0;
			for (const auto& e : mNodes[i].edges)
				lap += e.weight * (x[i] - x[e.to]);
			out[i] = mNodes[i].mass * x[i] + rate * lap;
		}
	};
	std::vector<double> x(previous), residual(n), direction(n), applied(n), z(n);
	multiply(x, applied);
	double rhs2 = 0;
	for (size_t i = 0; i < n; ++i)
	{
		const double rhs = mNodes[i].mass * previous[i];
		rhs2 += rhs * rhs;
		residual[i] = rhs - applied[i];
	}
	double last = 0;
	for (int iteration = 0; iteration < 4096; ++iteration)
	{
		if (Dot(residual, residual) <= 1e-22 * rhs2)
			return x;
		for (size_t i = 0; i < n; ++i)
			z[i] = residual[i] / (mNodes[i].mass + rate * mNodes[i].degree);
		const double rz = Dot(residual, z);
		const double beta = iteration ? rz / last : 0;
		for (size_t i = 0; i < n; ++i)
			direction[i] = z[i] + beta * direction[i];
		multiply(direction, applied);
		const double alpha = rz / Dot(direction, applied);
		for (size_t i = 0; i < n; ++i)
		{
			x[i] += alpha * direction[i];
			residual[i] -= alpha * applied[i];
		}
		last = rz;
	}
	throw std::runtime_error("Implicit heat reference did not converge. Check splat scales or reduce the time step.");
}
