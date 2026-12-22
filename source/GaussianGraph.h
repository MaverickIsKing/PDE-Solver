#pragma once
#include "GaussianScene.h"
#include "PDESolver.h"

// Values are indexed by active splats, independent of the camera and image size.
struct GaussianField
{
	struct Frame
	{
		std::vector<double> estimate, reference;
		double time = -1, rmse = 0;
	};
	std::vector<uint32_t> active;
	std::vector<Frame> frames;
	std::vector<double> startsOnly; // Final field without intermediate exits.
	Vector3d source{0};
	size_t edges = 0, probes = 0;
	uint64_t paths = 0, reused = 0, volumeEvents = 0;
	double low = 0, high = 1, maxError = 0;
	double startsRMSE = 0, heatDrift = 0, referenceDrift = 0;
};

class GaussianGraph
{
public:
	struct Edge
	{
		uint32_t to;
		double weight;
	};
	struct Node
	{
		uint32_t splat;
		double mass, degree;
		std::vector<Edge> edges;
	};

	enum class Guidance { BASE, RESTORATION };
	explicit GaussianGraph(const GaussianScene& scene, unsigned workers = 1, Guidance guidance = Guidance::BASE,
	                       const std::vector<double>& confidence = {});
	const std::vector<Node>& GetNodes() const { return mNodes; }
	// Independent implicit Euler reference for comparison with the graph walks.
	std::vector<double> ImplicitStep(const std::vector<double>& previous, double rate) const;
	// All three channels of an RGB right-hand side use the same exits.
	struct RGBStep
	{
		std::vector<Vector3d> estimate;
		size_t probes = 0;
		uint64_t paths = 0, reused = 0;
	};
	RGBStep SolveRGB(const std::vector<Vector3d>& observed, double rate,
	                 const PDESolver::Options& sampling, unsigned workers) const;
	GaussianField SolveHeat(const std::vector<double>& initial, const PDESolver::HeatOptions& options,
	                        bool keepFrames = true) const;

private:
	std::vector<Node> mNodes;
};
