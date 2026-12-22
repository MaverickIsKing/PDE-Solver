#pragma once
#include "GaussianGraph.h"
#include "BrushStroke.h"

class GaussianRGB
{
public:
	static constexpr double STRENGTH = 0.35;
	enum class Method { Independent, Probes, Shared };
	struct Options
	{
		int walks = BrushStroke::WALKS;
		uint64_t seed = 1;
	};
	struct Result
	{
		std::vector<Vector3d> delta;
		size_t paths = 0, steps = 0, deposits = 0, bytes = 0;
	};

	// Optional, untimed audit. Each sequence contains the Gaussian IDs
	// entered by one launch row, separated by END after each trajectory.
	static constexpr uint32_t END = UINT32_MAX;
	using Routes = std::vector<std::vector<uint32_t>>;

	explicit GaussianRGB(const GaussianGraph& graph) : mGraph(graph) {}
	Result Query(const std::vector<uint32_t>& ids, const std::vector<Vector3d>& changes,
	             const Options& sampling, unsigned workers, Method method = Method::Shared,
	             Routes* routes = nullptr) const;

private:
	const GaussianGraph& mGraph;
};
