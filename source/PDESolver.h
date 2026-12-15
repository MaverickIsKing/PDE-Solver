#pragma once
#include "BVH.h"
#include <functional>

// Solve -Delta u = source inside one closed SceneObject. The BVH borrows
// the object's world-space triangles, so keep the object alive during use.
class PDESolver
{
public:
	enum Method
	{
		WALK_ON_SPHERES,
		WALK_ON_PROBES
	};

	struct Problem
	{
		std::function<double(const Vector3d&)> boundary;
		double source = 0.0;
	};

	struct Options
	{
		Method method = WALK_ON_PROBES;
		int walks = 32; // WoS launches per query. WoP launches per probe.
		double epsilon = 0.0005;
		uint64_t seed = 1;
	};

	struct Result
	{
		std::vector<double> values; // Same order as the input points.
		std::vector<double> startsOnly; // Probe estimate before reusing exits.
		size_t probes = 0;
		uint64_t paths = 0;
		uint64_t reused = 0; // Intermediate exits are correlated with their paths.
	};

	explicit PDESolver(const SceneObject& boundary) : mBVH(boundary) {}
	const BVH& GetBVH() const { return mBVH; }
	Result Solve(const Problem& problem, const std::vector<Vector3d>& points, const Options& options) const;

private:
	BVH mBVH;
};
