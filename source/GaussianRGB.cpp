#include "GaussianRGB.h"
#include "PDEThreads.h"

namespace
{
using Method = GaussianRGB::Method;
constexpr uint32_t NONE = GaussianRGB::END, LAST = NONE - 1;

// Flat maps keep the temporary storage proportional to the local query.
// Values are dense indices assigned in insertion order.
class Index
{
	struct Entry { uint32_t key = NONE, value = 0; };
	std::vector<Entry> mTable;
	uint32_t mSize = 0;

	size_t Slot(uint32_t id) const
	{
		const auto mask = mTable.size() - 1;
		size_t i = (id * 0x9e3779b9u) & mask;
		while (mTable[i].key != NONE && mTable[i].key != id) i = (i + 1) & mask;
		return i;
	}

public:
	explicit Index(size_t limit)
	{
		if (!limit) return;
		size_t capacity = 2;
		while (capacity < 2 * limit) capacity *= 2;
		mTable.resize(capacity);
	}

	uint32_t Insert(uint32_t id)
	{
		auto& e = mTable[Slot(id)];
		if (e.key == NONE) e = {id, mSize++};
		return e.value;
	}
	uint32_t Find(uint32_t id) const
	{
		const auto& e = mTable[Slot(id)];
		return e.key == id ? e.value : NONE;
	}
	size_t Size() const { return mSize; }
	size_t Bytes() const { return mTable.capacity() * sizeof(Entry); }
};

// SplitMix64. Each trajectory owns its random stream. In particular the
// first stratified edge stays identical even when the walk length changes.
struct Stream
{
	uint64_t state;
	Stream(uint32_t row, int path, uint64_t seed)
	    : state((uint64_t(row) * 2048 + path + 1) * 0x632be59bd9b4e019ULL + seed) {}

	double Random01()
	{
		uint64_t x = (state += 0x9e3779b97f4a7c15ULL);
		x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
		x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
		return double((x ^ (x >> 31)) >> 11) * 0x1.0p-53;
	}
};

size_t Pick(const GaussianGraph::Node& row, double r, uint32_t exclude = NONE)
{
	size_t result = row.edges.size();
	for (size_t k = 0; k < row.edges.size(); ++k)
	{
		const auto& edge = row.edges[k];
		if (edge.to == exclude) continue;
		result = k;
		r -= edge.weight;
		if (r <= 0) break;
	}
	if (result == row.edges.size()) throw std::logic_error("Graph walk has no exit.");
	return result;
}

struct Counts { size_t paths = 0, steps = 0, deposits = 0; };

// Record the entry into j BEFORE drawing the next exit. A trajectory's
// terminal color is a sample of u_j conditional on this prefix.
template<bool probes, class Visit, class Source>
Vector3d Trace(const GaussianGraph& graph, uint32_t i, size_t edge, Stream& rng,
               Visit visit, Source source, Counts& count)
{
	constexpr double inverse = 1 / GaussianRGB::STRENGTH;
	const auto* from = &graph.Get(i);
	for (int step = 0; step < 100000; ++step)
	{
		++count.steps;
		const auto [j, w] = from->edges[edge];
		visit(j);
		const auto& to = graph.Get(j);
		const double mj = to.mass * inverse;
		if constexpr (!probes)
		{
			// Conventional absorption at j, otherwise a weighted neighbor.
			const double r = rng.Random01() * (mj + to.degree) - mj;
			if (r <= 0 || !to.degree) return source(j);
			edge = Pick(to, r);
			i = j;
			from = &to;
		}
		else
		{
			// Enter {i,j} at j. Row j of the inverse of its 2x2 system is
			// proportional to (w,a). This integrates all internal bounces.
			const double mi = from->mass * inverse, a = mi + from->degree;
			const double stop = a * mj + w * mi;
			const double forward = a * (to.degree - w), back = w * (from->degree - w);
			if (!(stop > 0 && std::isfinite(stop + forward + back)))
				throw std::runtime_error("Ill-conditioned two-site probe.");
			const double r = rng.Random01() * (stop + forward + back) - stop;
			if (r <= 0 || (!forward && !back))
				return (w * mi * source(i) + a * mj * source(j)) / stop;
			// Conditional on the exit side, the remaining random number
			// is uniform over the total weight of its outside edges.
			if (r <= forward || !back)
			{
				edge = Pick(to, r / a, i);
				i = j;
				from = &to;
			}
			else edge = Pick(*from, (r - forward) / w, j);
		}
	}
	throw std::runtime_error("Graph walk exceeded the step limit.");
}

// One pool per deterministic work group. The next field links the first
// visits of the current path. Reset it on deposit to avoid allocating a
// path list or counting returns to a site as independent observations.
struct Pool
{
	Vector3d sum{0};
	uint32_t visits = 0, next = NONE;
};

struct Launch
{
	std::array<uint32_t, GaussianGraph::K> site{};
	std::array<uint16_t, GaussianGraph::K> starts{};
};

template<Method method>
GaussianRGB::Result Solve(const GaussianGraph& graph, const std::vector<uint32_t>& ids,
                          const std::vector<Vector3d>& changes, const GaussianRGB::Options& sampling,
                          unsigned workers, GaussianRGB::Routes* routes)
{
	const size_t n = ids.size();
	GaussianRGB::Result result;
	if (routes) routes->assign(n, {});
	if (!n) return result;
	result.delta.resize(n);
	// Test the template argument directly so MSVC can also evaluate it
	// inside the nested worker and visit lambdas without a local capture.
	Index inputs(n), donors(method == Method::Shared ? std::min(graph.Size(), n * GaussianGraph::K) : 0);
	std::vector<Launch> launches(method == Method::Shared ? n : 0);
	for (size_t k = 0; k < n; ++k)
	{
		if (inputs.Insert(ids[k]) != k) throw std::invalid_argument("Duplicate Gaussian in query.");
		if constexpr (method == Method::Shared)
		{
			const auto& edges = graph.Get(ids[k]).edges;
			for (size_t e = 0; e < edges.size(); ++e)
				launches[k].site[e] = donors.Insert(edges[e].to);
		}
	}
	const auto source = [&](uint32_t id) -> Vector3d {
		const auto k = inputs.Find(id);
		return k == NONE ? Vector3d(0) : changes[k];
	};
	const auto absorption = [](const GaussianGraph::Node& row) {
		return row.mass / (row.mass + GaussianRGB::STRENGTH * row.degree);
	};

	// The same groups are reduced in the same order on every CPU. The
	// renderer's worker loop assigns groups dynamically, without atomics
	// on the RGB sums. Each lane handles at most ceil(10M/24)*2048 paths.
	const size_t groups = std::min<size_t>(24, n);
	std::vector<Counts> stats(groups);
	std::vector<Pool> pools(groups * donors.Size());
	PDEThreads::Run(groups, workers, [&](size_t lane) {
		auto& count = stats[lane];
		const auto base = lane * donors.Size();
		for (size_t q = lane; q < n; q += groups)
		{
			const auto id = ids[q];
			const auto& row = graph.Get(id);
			if (!row.degree)
			{
				result.delta[q] = changes[q];
				continue;
			}
			Vector3d sum(0);
			for (int path = 0; path < sampling.walks; ++path)
			{
				Stream rng(id, path, sampling.seed);
				const double r = (path + rng.Random01()) / sampling.walks;
				const auto edge = Pick(row, r * row.degree);
				if constexpr (method == Method::Shared) ++launches[q].starts[edge];
				uint32_t head = LAST;
				const auto visit = [&](uint32_t j) {
					if (routes) (*routes)[q].push_back(j);
					if constexpr (method == Method::Shared)
					{
						const auto site = donors.Find(j);
						if (site == NONE) return;
						auto& pool = pools[base + site];
						if (pool.next == NONE)
						{
							pool.next = head;
							head = site;
						}
					}
				};
				const auto rgb = Trace<method != Method::Independent>(graph, id, edge, rng, visit, source, count);
				++count.paths;
				if (routes) (*routes)[q].push_back(NONE);
				if constexpr (method == Method::Shared)
				{
					while (head != LAST)
					{
						auto& pool = pools[base + head];
						head = pool.next;
						pool.next = NONE;
						pool.sum += rgb;
						++pool.visits;
						++count.deposits;
					}
				}
				else sum += rgb;
			}
			if constexpr (method != Method::Shared)
			{
				const auto stay = absorption(row);
				result.delta[q] = stay * changes[q] + ((1 - stay) / sampling.walks) * sum;
			}
		}
	});

	if constexpr (method == Method::Shared)
	{
		// Collapse the independent first arrivals at j. Use exactly the
		// original first-edge counts to reconstruct every requesting q.
		for (size_t s = 0; s < donors.Size(); ++s)
		{
			Vector3d total(0);
			size_t visits = 0;
			for (size_t lane = 0; lane < groups; ++lane)
			{
				const auto& pool = pools[lane * donors.Size() + s];
				total += pool.sum;
				visits += pool.visits;
			}
			if (visits) pools[s].sum = total / double(visits);
		}
		for (size_t q = 0; q < n; ++q)
		{
			const auto& row = graph.Get(ids[q]);
			if (!row.degree) continue;
			Vector3d sum(0);
			const auto& launch = launches[q];
			for (size_t e = 0; e < row.edges.size(); ++e)
				if (launch.starts[e]) sum += double(launch.starts[e]) * pools[launch.site[e]].sum;
			const auto stay = absorption(row);
			result.delta[q] = stay * changes[q] + ((1 - stay) / sampling.walks) * sum;
		}
	}
	for (const auto& c : stats)
	{
		result.paths += c.paths;
		result.steps += c.steps;
		result.deposits += c.deposits;
	}
	// All solver-owned heap arrays coexist here. Measure their allocated
	// capacities, excluding caller inputs, shared geometry and audit logs.
	result.bytes = inputs.Bytes() + donors.Bytes() + launches.capacity() * sizeof(Launch) +
	               pools.capacity() * sizeof(Pool) + stats.capacity() * sizeof(Counts) +
	               result.delta.capacity() * sizeof(Vector3d);
	return result;
}
} // namespace

GaussianRGB::Result GaussianRGB::Query(const std::vector<uint32_t>& ids, const std::vector<Vector3d>& changes,
                                      const Options& sampling, unsigned workers, Method method, Routes* routes) const
{
	if (!workers || ids.size() != changes.size() || sampling.walks < 1 || sampling.walks > 2048)
		throw std::invalid_argument("Supply one RGB change per splat, 1 to 2048 walks and a positive worker count.");
	for (size_t i = 0; i < ids.size(); ++i)
		if (ids[i] >= mGraph.Size() || mGraph.Erased()[ids[i]] || !std::isfinite(glm::length(changes[i])))
			throw std::invalid_argument("Invalid RGB change or erased splat.");
	switch (method)
	{
	case Method::Independent: return Solve<Method::Independent>(mGraph, ids, changes, sampling, workers, routes);
	case Method::Probes: return Solve<Method::Probes>(mGraph, ids, changes, sampling, workers, routes);
	case Method::Shared: return Solve<Method::Shared>(mGraph, ids, changes, sampling, workers, routes);
	}
	throw std::invalid_argument("Unknown graph walk method.");
}
