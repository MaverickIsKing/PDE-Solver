#include "GaussianGraph.h"
#include "PDEThreads.h"
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace
{
using Node = GaussianGraph::Node;
using RGB = GaussianGraph::RGB;
using Step = GaussianGraph::RGBStep;

void CheckField(size_t n, const RGB& colors, double rate, unsigned workers)
{
	if (colors.size() != n || !workers || !(rate > 0 && std::isfinite(rate)))
		throw std::invalid_argument("Expected one RGB value per graph node, positive strength and CPU workers.");
}

void CheckWalk(const PDESolver::Options& sampling)
{
	if (sampling.method != PDESolver::WALK_ON_PROBES || sampling.walks < 1)
		throw std::invalid_argument("Use at least one walk per RGB probe.");
}

// SplitMix64 avoids constructing a large generator for each short path.
// A stream belongs to a graph row, independent of which worker claims it.
struct Stream
{
	uint64_t state;
	Stream(uint32_t row, uint64_t seed) : state((uint64_t(row) + 1) * 0x632be59bd9b4e019ULL + seed) {}

	double Random01()
	{
		uint64_t x = (state += 0x9e3779b97f4a7c15ULL);
		x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
		x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
		return double((x ^ (x >> 31)) >> 11) * 0x1.0p-53;
	}
};

constexpr size_t GROUP = 16;
constexpr uint32_t NONE = std::numeric_limits<uint32_t>::max();

// Crossing i -> j enters the two-node probe {i,j} at j. Divide the
// screened system by rate. With a = m_i/rate + degree_i, row j of the
// inverse is proportional to (w, a). This sums every bounce on the
// internal edge exactly. The determinant cancels in the three masses.
template <typename Lookup>
Vector3d Trace(uint32_t i, const std::vector<Node>& nodes, const RGB& observed, double rate,
               const Lookup& lookup, double start, Stream& rng, uint64_t& reused)
{
	uint32_t skip = NONE;
	double r = start * nodes[i].degree;
	const double inverse = 1 / rate;
	for (int step = 0; step < 100000; ++step)
	{
		const auto& from = nodes[i];
		uint32_t j = NONE;
		double w = 0;
		for (const auto& e : from.edges)
			if (e.to != skip)
			{
				j = e.to;
				w = e.weight;
				r -= w;
				if (r <= 0) break;
			}
		if (j == NONE)
			throw std::runtime_error("RGB probe has no exit.");
		// The decision depends only on the row ID. A completed estimate
		// has the required expectation and cannot depend on this path.
		if (const auto* known = lookup(j))
		{
			++reused;
			return *known;
		}
		const auto& to = nodes[j];
		const double mi = from.mass * inverse, mj = to.mass * inverse;
		const double a = mi + from.degree;
		const double stop = a * mj + w * mi;
		const double forward = a * (to.degree - w), back = w * (from.degree - w);
		if (!(stop > 0 && std::isfinite(stop + forward + back)))
			throw std::runtime_error("Ill-conditioned RGB probe. Check confidence and strength.");
		r = rng.Random01() * (stop + forward + back) - stop;
		if (r <= 0 || (forward == 0 && back == 0))
			return (observed[j] * (a * mj) + observed[i] * (w * mi)) / stop;

		// Conditional on this exit, the remainder is uniform across its
		// outside edges. Carry it into the next step without resampling.
		if (r <= forward || back == 0)
		{
			r /= a;
			skip = i;
			i = j;
		}
		else
		{
			r = (r - forward) / w;
			skip = j;
		}
	}
	throw std::runtime_error("RGB walk exceeded the step limit. Reduce the smoothing strength.");
}

struct Counts
{
	uint64_t starts = 0, reused = 0;
};

template <typename Lookup>
Vector3d Sample(uint32_t i, const std::vector<Node>& nodes, const RGB& observed, double rate,
                const PDESolver::Options& sampling, const Lookup& lookup, Counts& count)
{
	const auto& node = nodes[i];
	if (node.degree == 0) return observed[i];
	++count.starts;
	Stream rng(i, sampling.seed);
	Vector3d sum(0);
	for (int path = 0; path < sampling.walks; ++path)
	{
		// Stratify the first exit. Each interval has equal probability.
		const double start = (path + rng.Random01()) / sampling.walks;
		sum += Trace(i, nodes, observed, rate, lookup, start, rng, count.reused);
	}
	// Integrate the possibility of absorption at the launch point.
	return (observed[i] * node.mass + rate * node.degree * sum / double(sampling.walks)) /
	       (node.mass + rate * node.degree);
}

void Total(Step& result, const std::vector<Counts>& counts, int walks)
{
	for (const auto& c : counts)
	{
		result.probes += c.starts;
		result.reused += c.reused;
	}
	result.paths = result.probes * uint64_t(walks);
}

constexpr size_t TILE = 512;
Vector3d Neighbors(const Node& node, const RGB& values)
{
	Vector3d sum(0);
	for (const auto& e : node.edges)
		sum += e.weight * values[e.to];
	return sum;
}
} // namespace

GaussianGraph::RGBStep GaussianGraph::QueryRGB(const RGB& observed, double rate, const PDESolver::Options& sampling,
                                               const std::vector<uint32_t>& queries, unsigned workers, bool reuse) const
{
	CheckField(mNodes.size(), observed, rate, workers);
	CheckWalk(sampling);
	RGBStep result;
	result.estimate.resize(queries.size());
	if (queries.empty()) return result;

	// Duplicate requests refer to the same random estimate. Preserve input
	// order and count only unique launches. Never allocate a graph-sized map.
	std::unordered_map<uint32_t, size_t> selected;
	std::vector<uint32_t> rows;
	for (auto i : queries)
	{
		if (i >= mNodes.size()) throw std::out_of_range("Unknown RGB graph row.");
		if (selected.emplace(i, rows.size()).second) rows.push_back(i);
	}
	const size_t n = rows.size();
	RGB estimates(n);
	std::vector<Counts> counts(n);

	// Widely scattered queries rarely meet on a short screened walk. Skip
	// synchronization unless the request has at least one internal
	// neighbor per row on average. The estimator is valid either way.
	size_t neighbors = 0;
	if (reuse)
		for (auto i : rows)
		{
			for (const auto& e : mNodes[i].edges) neighbors += selected.count(e.to);
			if (neighbors >= n) break;
		}
	if (neighbors < n)
	{
		PDEThreads::Run(n, workers, [&](size_t q) {
			const auto miss = [](uint32_t) -> const Vector3d* { return nullptr; };
			estimates[q] = Sample(rows[q], mNodes, observed, rate, sampling, miss, counts[q]);
		});
	}
	else
	{
		// A collision in this direct-mapped cache only costs a missed reuse.
		size_t capacity = 1;
		while (capacity < n) capacity *= 2;
		capacity *= 4;
		std::vector<size_t> cache(capacity, n);
		const auto lookup = [&](uint32_t j) -> const Vector3d* {
			const auto q = cache[j & (capacity - 1)];
			return q < n && rows[q] == j ? &estimates[q] : nullptr;
		};
		size_t first = 0;
		for (size_t last : {n / 8, n * 3 / 8, n})
		{
			PDEThreads::Run(last - first, workers, [&](size_t index) {
				const size_t q = first + index;
				estimates[q] = Sample(rows[q], mNodes, observed, rate, sampling, lookup, counts[q]);
			});
			for (size_t q = first; q < last; ++q) cache[rows[q] & (capacity - 1)] = q;
			first = last;
		}
	}
	for (size_t q = 0; q < queries.size(); ++q)
	{
		const auto& value = estimates[selected.at(queries[q])];
		if (!std::isfinite(glm::dot(value, value))) throw std::invalid_argument("Non-finite RGB sample.");
		result.estimate[q] = value;
	}
	Total(result, counts, sampling.walks);
	return result;
}

GaussianGraph::RGBStep GaussianGraph::SolveEdgeProbes(const RGB& observed, double rate, const PDESolver::Options& sampling,
                                                      unsigned workers, bool reuse) const
{
	const size_t n = mNodes.size();
	CheckField(n, observed, rate, workers);
	CheckWalk(sampling);
	RGBStep result;
	auto& colors = result.estimate;
	colors.resize(n);
	std::vector<Counts> counts((n + TILE - 1) / TILE);
	// Interleave three passes in spatial order. The first two splats of
	// each group use independent walks. Each later pass can stop at any
	// completed row. Workers never read rows being updated by their peers.
	size_t first = 0;
	for (size_t last : {size_t(2), size_t(6), GROUP})
	{
		PDEThreads::Run(counts.size(), workers, [&](size_t tile) {
			const size_t end = std::min(n, (tile + 1) * TILE);
			Counts local;
			for (size_t base = tile * TILE; base < end; base += GROUP)
				for (size_t i = base + first; i < std::min(base + last, end); ++i)
				{
					if (!std::isfinite(glm::dot(observed[i], observed[i])))
						throw std::invalid_argument("Non-finite RGB value.");
					const auto lookup = [&](uint32_t j) { return reuse && j % GROUP < first ? &colors[j] : nullptr; };
					colors[i] = Sample(uint32_t(i), mNodes, observed, rate, sampling, lookup, local);
				}
			counts[tile].starts += local.starts;
			counts[tile].reused += local.reused;
		});
		first = last;
	}
	Total(result, counts, sampling.walks);
	return result;
}

void GaussianGraph::RefineRGB(const RGB& observed, RGB& estimate, double rate, int sweeps, unsigned workers) const
{
	const size_t n = mNodes.size();
	CheckField(n, observed, rate, workers);
	if (estimate.size() != n || &estimate == &observed || sweeps < 0)
		throw std::invalid_argument("Use separate RGB buffers and a nonnegative refinement count.");
	if (!sweeps) return;
	// F(u) conditions on the next exit by summing all neighbor weights.
	// The two-step extrapolation preserves the same fixed point. This
	// deterministic pass reduces sampling variance without calling PCG.
	RGB previous(n);
	for (int k = 0; k < sweeps; ++k)
	{
		PDEThreads::RunRows<TILE>(n, workers, [&](size_t i) {
			const auto& node = mNodes[i];
			const auto value = (observed[i] * node.mass + rate * Neighbors(node, estimate)) /
			                   (node.mass + rate * node.degree);
			previous[i] = k ? value + 0.55 * (value - previous[i]) : value;
		});
		estimate.swap(previous);
	}
}

// Jacobi-preconditioned CG with independent channel coefficients. Compute
// all three matrix products in one pass. Fixed-size partial sums make the
// reduction order independent of the worker count.
GaussianGraph::RGB GaussianGraph::ImplicitRGB(const RGB& observed, double rate, unsigned workers, int iterations) const
{
	const size_t n = mNodes.size();
	CheckField(n, observed, rate, workers);
	if (iterations < 0 || iterations > 4096)
		throw std::invalid_argument("Use 0 to converge or a PCG budget of 1 to 4096 iterations.");

	struct Sum
	{
		Vector3d dot{0}, residual2{0}, rhs2{0};
	};
	std::vector<Sum> partial((n + TILE - 1) / TILE);
	const auto reduce = [&](auto evaluate) {
		PDEThreads::Run(partial.size(), workers, [&](size_t tile) {
			Sum sum;
			const size_t end = std::min(n, (tile + 1) * TILE);
			for (size_t i = tile * TILE; i < end; ++i)
				evaluate(i, sum);
			partial[tile] = sum;
		});
		Sum total;
		for (const auto& s : partial)
		{
			total.dot += s.dot;
			total.residual2 += s.residual2;
			total.rhs2 += s.rhs2;
		}
		return total;
	};
	const auto lap = [&](const RGB& x, size_t i) {
		const auto& node = mNodes[i];
		return node.degree * x[i] - Neighbors(node, x);
	};
	RGB x(observed), r(n), direction(n), applied(n);
	std::vector<double> inverse(n);
	auto state = reduce([&](size_t i, Sum& sum) {
		const auto& a = mNodes[i];
		inverse[i] = 1 / (a.mass + rate * a.degree);
		const auto rhs = a.mass * observed[i];
		r[i] = -rate * lap(observed, i);
		direction[i] = inverse[i] * r[i];
		sum.dot += r[i] * direction[i];
		sum.residual2 += r[i] * r[i];
		sum.rhs2 += rhs * rhs;
	});
	const Vector3d tolerance = 1e-22 * state.rhs2;
	bool active[3] = {true, true, true};
	for (int step = 0; step <= 4096; ++step)
	{
		// A constant or zero color channel may be converged at entry.
		for (int c = 0; c < 3; ++c)
		{
			if (!std::isfinite(state.residual2[c]) || !std::isfinite(tolerance[c]))
				throw std::invalid_argument("Non-finite RGB system.");
			active[c] = active[c] && state.residual2[c] > tolerance[c];
		}
		if ((!active[0] && !active[1] && !active[2]) || (iterations && step == iterations))
			return x;
		if (step == 4096) break;

		const auto denominator = reduce([&](size_t i, Sum& sum) {
			applied[i] = mNodes[i].mass * direction[i] + rate * lap(direction, i);
			sum.dot += direction[i] * applied[i];
		}).dot;
		Vector3d alpha(0);
		for (int c = 0; c < 3; ++c)
			if (active[c])
			{
				if (!(denominator[c] > 0 && std::isfinite(denominator[c]) && state.dot[c] > 0))
					throw std::runtime_error("Invalid RGB PCG direction.");
				alpha[c] = state.dot[c] / denominator[c];
			}
		const auto next = reduce([&](size_t i, Sum& sum) {
			x[i] += alpha * direction[i];
			r[i] -= alpha * applied[i];
			sum.dot += inverse[i] * r[i] * r[i];
			sum.residual2 += r[i] * r[i];
		});
		if (iterations != step + 1)
		{
			Vector3d beta(0);
			for (int c = 0; c < 3; ++c)
				if (active[c]) beta[c] = next.dot[c] / state.dot[c];
			PDEThreads::RunRows<TILE>(n, workers, [&](size_t i) {
				direction[i] = inverse[i] * r[i] + beta * direction[i];
			});
		}
		state = next;
	}
	throw std::runtime_error("RGB PCG did not converge. Check splat confidence or reduce smoothing.");
}
