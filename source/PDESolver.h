#pragma once
#include "BVH.h"
#include <functional>

// The slice selects the starting points. All walks move freely in 3D.
struct PDESlice
{
	int size;
	Vector3d center;
	double spacing;
	std::vector<Vector3d> points;
	std::vector<int> pixels;

	Vector3d GetPoint(int row, int col) const
	{
		return {center.x, center.y + (size / 2.0 - row - 0.5) * spacing,
		        center.z + (size / 2.0 - col - 0.5) * spacing};
	}
};

// Solve steady and transient problems inside one closed SceneObject. The BVH
// borrows the object's world-space triangles, so keep it alive during use.
class PDESolver
{
public:
	enum Method
	{
		WALK_ON_SPHERES,
		WALK_ON_PROBES,
		SPACE_TIME_WALK_ON_PROBES // Heat only. Integrate first-exit probabilities.
	};

	struct Problem
	{
		// -div(D grad u) + drift.grad u + absorption*u = source.
		// D is diagonal and all coefficients are constant in world coordinates.
		// A nonzero drift currently requires a zero source.
		std::function<double(const Vector3d&)> boundary;
		double source = 0.0;
		double absorption = 0.0;
		Vector3d drift{0};
		Vector3d diffusion{1};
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

	struct HeatProblem
	{
		// This callable lets either baseline skip interior sampling when
		// a surviving walk has a known, spatially uniform payoff.
		struct Uniform
		{
			double value;
			double operator()(const Vector3d&) const { return value; }
		};
		std::function<double(const Vector3d&)> initial;
		std::function<double(const Vector3d&, double)> boundary;
		const Uniform* ConstantInitial() const { return initial.target<Uniform>(); }
	};

	struct HeatOptions
	{
		double diffusivity = 0.1; // World length squared per unit of time.
		double duration = 0.2;
		int frames = 61; // Includes both the initial and final states.
		Options sampling{WALK_ON_SPHERES, 128};
		unsigned workers = 1; // Use more only for thread-safe initial and boundary functions.
	};

	struct HeatResult
	{
		std::vector<Result> frames; // Same query order at each observation time.
		uint64_t steps = 0; // Sphere samples shared across all frames.
	};

	explicit PDESolver(const SceneObject& boundary) : mBVH(boundary) {}
	const BVH& GetBVH() const { return mBVH; }
	PDESlice MakeSlice(int size, double x) const;
	// Multiple workers may call the boundary function concurrently.
	Result Solve(const Problem& problem, const std::vector<Vector3d>& points, const Options& options,
	             unsigned workers = 1) const;
	HeatResult SolveHeat(const HeatProblem& problem, const std::vector<Vector3d>& points, const HeatOptions& options) const;
	HeatResult SolveHeat(const HeatProblem& problem, const PDESlice& slice, const HeatOptions& options) const
	{
		return SolveHeat(problem, slice.points, options);
	}

private:
	BVH mBVH;
};
