#pragma once
#include "PDESolver.h"
#include <memory>

namespace HeatPaths { struct Cache; }

// Transient Dirichlet data on a fixed mesh. Neither replay mode needs
// the scene or BVH after construction.
class SpaceTimeHeat
{
public:
	enum class Storage
	{
		Boundary, // Compact delays and boundary feet for uniform initial data.
		Interior  // Also record centered spheres for arbitrary initial values.
	};

	struct Settings
	{
		int walks = 128; // Launches per probe.
		double epsilon = 0.0005;
		uint64_t seed = 1;
		unsigned workers = 1;
		bool reuse = true; // Also collect first visits to other probes.
	};

	struct Jump
	{
		double time;
		std::function<double(const Vector3d&)> change; // Signed change at a mesh point.
	};

	struct Problem
	{
		double initial = 0;
		std::vector<Jump> jumps; // Boundary = initial + sum of changes active by t.
	};

	struct Stats
	{
		size_t probes = 0;
		uint64_t paths = 0, reused = 0, steps = 0;
		size_t bytes = 0; // Geometry payload, excluding allocator overhead and shared kernel tables.
	};

	enum class Normalization
	{
		Mass, // Divide by total importance weight, as in the original heat WoP.
		Count // Divide by the number of exits, for studying ratio bias.
	};

	struct Response
	{
		std::vector<PDESolver::Result> frames; // Includes the paired launch-only estimate.
		// Optional [time][point] derivatives of the full estimate.
		std::vector<std::vector<double>> rate, diffusivityDerivative;
	};

	SpaceTimeHeat(const PDESolver& solver, const std::vector<Vector3d>& points, const Settings& settings,
	              Storage storage = Storage::Boundary);
	const Stats& GetStats() const;

	// Requires Storage::Interior. Use finite, nondecreasing, nonnegative
	// times and positive world-space diffusivity. Both callbacks may run
	// on multiple workers. At time zero the initial value takes precedence.
	PDESolver::HeatResult EvaluateField(const PDESolver::HeatProblem& problem, const std::vector<double>& times,
	                                    double diffusivity) const;

	// Times are nonnegative and nondecreasing, in physical units. At t=0
	// return the initial value even on the shell. At a boundary jump, shell
	// values are right-continuous and the reported regular rate is zero.
	Response Evaluate(const Problem& problem, const std::vector<double>& times, double diffusivity,
	                  bool derivatives = false, Normalization normalization = Normalization::Mass) const;

private:
	std::shared_ptr<const HeatPaths::Cache> mCache;
};
