#pragma once
#include "GaussianScene.h"
#include <array>
#include <atomic>
#include <vector>

// Keep only a spatial index at startup. The first path visiting a Gaussian
// creates that adjacency row. Splat IDs remain stable across edit and undo.
class GaussianGraph
{
public:
	static constexpr size_t K = 10;
	struct Edge { uint32_t to; double weight; };
	struct Node
	{
		double mass = 1, degree = 0;
		std::vector<Edge> edges;
	};
	GaussianGraph(const GaussianScene& scene, const std::vector<double>& confidence);
	GaussianGraph(const GaussianGraph&) = delete;
	GaussianGraph& operator=(const GaussianGraph&) = delete;
	~GaussianGraph();

	const Node& Get(uint32_t id) const;
	size_t Size() const { return mScene.splats.size(); }
	size_t Active() const { return mActive; }
	size_t Built() const { return mBuilt.load(); }
	const std::vector<uint8_t>& Erased() const { return mErased; }
	// Change topology only between parallel queries.
	void SetErased(const std::vector<uint32_t>& ids, bool erased);
	uint64_t Revision() const { return mRevision; }

private:
	using Neighbor = std::pair<double, uint32_t>;
	struct Nearest
	{
		std::array<Neighbor, K> best;
		size_t size = 0;
		void Consider(Neighbor candidate);
		bool Contains(uint32_t id) const;
	};

	const GaussianScene& mScene;
	std::vector<double> mConfidence;
	std::vector<uint32_t> mOrder;
	std::vector<uint8_t> mAxis, mErased;
	mutable std::vector<std::atomic<Node*>> mNodes;
	mutable std::atomic<size_t> mBuilt{0};
	size_t mActive = 0;
	uint64_t mRevision = 0;
	double mMinVariance;

	void Split(size_t begin, size_t end);
	void Search(uint32_t id, size_t begin, size_t end, Nearest& nearest) const;
	Nearest Find(uint32_t id) const;
	Node Build(uint32_t id) const;
	void Invalidate(uint32_t id);
};
