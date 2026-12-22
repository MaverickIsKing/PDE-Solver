#include "GaussianGraph.h"
#include <memory>

namespace
{
constexpr size_t LEAF = 16;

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
} // namespace

GaussianGraph::GaussianGraph(const GaussianScene& scene, const std::vector<double>& confidence)
    : mScene(scene), mConfidence(confidence), mErased(scene.splats.size()), mNodes(scene.splats.size())
{
	if (!confidence.empty() && (confidence.size() != Size() ||
	    !std::all_of(confidence.begin(), confidence.end(), [](double v) { return std::isfinite(v) && v > 0; })))
		throw std::invalid_argument("Expected a positive confidence for each Gaussian.");
	const auto radius = scene.GetBounds().radius;
	mMinVariance = 1e-12 * radius * radius;
	mOrder.reserve(Size());
	for (size_t i = 0; i < Size(); ++i)
	{
		mNodes[i].store(nullptr, std::memory_order_relaxed);
		if (scene.splats[i].Active()) mOrder.push_back(uint32_t(i));
	}
	mActive = mOrder.size();
	mAxis.resize(mActive);
	Split(0, mActive);
}

GaussianGraph::~GaussianGraph()
{
	for (auto& p : mNodes) delete p.load(std::memory_order_relaxed);
}

void GaussianGraph::Split(size_t begin, size_t end)
{
	if (end - begin <= LEAF) return;
	Vector3f lo(FLT_MAX), hi(-FLT_MAX);
	for (size_t i = begin; i < end; ++i)
	{
		const auto& p = mScene.splats[mOrder[i]].center;
		lo = glm::min(lo, p);
		hi = glm::max(hi, p);
	}
	const auto d = hi - lo;
	int axis = d.y > d.x ? 1 : 0;
	if (d.z > d[axis]) axis = 2;
	const auto mid = (begin + end) / 2;
	mAxis[mid] = uint8_t(axis);
	std::nth_element(mOrder.begin() + begin, mOrder.begin() + mid, mOrder.begin() + end,
	                 [&](uint32_t a, uint32_t b) {
		const auto x = mScene.splats[a].center[axis], y = mScene.splats[b].center[axis];
		return x == y ? a < b : x < y;
	});
	Split(begin, mid);
	Split(mid + 1, end);
}

void GaussianGraph::Nearest::Consider(Neighbor candidate)
{
	if (size < K)
	{
		best[size++] = candidate;
		if (size == K) std::make_heap(best.begin(), best.end());
	}
	else if (candidate < best.front())
	{
		std::pop_heap(best.begin(), best.end());
		best.back() = candidate;
		std::push_heap(best.begin(), best.end());
	}
}

bool GaussianGraph::Nearest::Contains(uint32_t id) const
{
	for (size_t i = 0; i < size; ++i)
		if (best[i].second == id) return true;
	return false;
}

void GaussianGraph::Search(uint32_t id, size_t begin, size_t end, Nearest& nearest) const
{
	const Vector3d p(mScene.splats[id].center);
	const auto consider = [&](uint32_t other) {
		const auto d = p - Vector3d(mScene.splats[other].center);
		if (other != id) nearest.Consider({glm::dot(d, d), other});
	};
	if (end - begin <= LEAF)
	{
		for (size_t i = begin; i < end; ++i) consider(mOrder[i]);
		return;
	}
	const size_t mid = (begin + end) / 2;
	const int axis = mAxis[mid];
	const auto j = mOrder[mid];
	consider(j);
	const double split = p[axis] - mScene.splats[j].center[axis];
	Search(id, split < 0 ? begin : mid + 1, split < 0 ? mid : end, nearest);
	if (nearest.size < K || split * split <= nearest.best.front().first)
		Search(id, split < 0 ? mid + 1 : begin, split < 0 ? end : mid, nearest);
}

GaussianGraph::Nearest GaussianGraph::Find(uint32_t id) const
{
	Nearest result;
	Search(id, 0, mOrder.size(), result);
	return result;
}

GaussianGraph::Node GaussianGraph::Build(uint32_t id) const
{
	Node node;
	node.mass = mConfidence.empty() ? 1 : mConfidence[id];
	const auto& a = mScene.splats[id];
	if (!a.Active() || mErased[id]) return node;
	const auto sigma = a.Covariance();
	const auto nearest = Find(id);
	node.edges.reserve(nearest.size);
	for (size_t k = 0; k < nearest.size; ++k)
	{
		const uint32_t j = nearest.best[k].second;
		// Mutual nearest neighbors give a symmetric Laplacian without
		// constructing the reverse edge list of the entire scene.
		if (mErased[j] || !Find(j).Contains(id)) continue;
		const auto& b = mScene.splats[j];
		const auto d = Vector3d(a.center) - Vector3d(b.center);
		const auto color = Vector3d(a.BaseColor()) - Vector3d(b.BaseColor());
		const double d2 = Distance(d, sigma + b.Covariance(), mMinVariance);
		const double material = 2 / (1.0 / a.conductivity + 1.0 / b.conductivity);
		const double weight = material * std::sqrt(double(a.opacity) * b.opacity) *
		    std::exp(-0.5 * d2 - 8 * glm::dot(color, color) - std::max(a.boundary, b.boundary));
		if (weight >= 1e-8) node.edges.push_back({j, weight});
	}
	std::sort(node.edges.begin(), node.edges.end(), [](auto a, auto b) { return a.to < b.to; });
	for (auto edge : node.edges) node.degree += edge.weight;
	return node;
}

const GaussianGraph::Node& GaussianGraph::Get(uint32_t id) const
{
	auto& slot = mNodes.at(id);
	if (auto* ready = slot.load(std::memory_order_acquire)) return *ready;
	// Two CPU walks can reach a new row simultaneously. Publish one fully
	// initialized row and let the losing worker dispose of its own copy.
	auto fresh = std::make_unique<Node>(Build(id));
	Node* other = nullptr;
	if (!slot.compare_exchange_strong(other, fresh.get(), std::memory_order_acq_rel)) return *other;
	mBuilt.fetch_add(1, std::memory_order_relaxed);
	return *fresh.release();
}

void GaussianGraph::Invalidate(uint32_t id)
{
	if (auto* old = mNodes[id].exchange(nullptr))
	{
		delete old;
		--mBuilt;
	}
}

void GaussianGraph::SetErased(const std::vector<uint32_t>& ids, bool erased)
{
	for (auto id : ids)
		if (id >= Size()) throw std::invalid_argument("Invalid edit ID.");
	for (auto id : ids)
	{
		if (bool(mErased[id]) == erased) continue;
		mErased[id] = erased;
		if (!mScene.splats[id].Active()) continue;
		if (erased) --mActive;
		else ++mActive;
		// Delete incident edges, without creating new bridges across a hole.
		// Mutuality makes this set sufficient when undo restores a vertex.
		const auto nearest = Find(id);
		Invalidate(id);
		for (size_t i = 0; i < nearest.size; ++i) Invalidate(nearest.best[i].second);
		++mRevision;
	}
}
