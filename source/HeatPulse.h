#pragma once
#include "SpaceTimeHeat.h"

// A common boundary pulse for the CLI, benchmarks and validation tests.
// The analytic solution is available only for the axis-aligned cube.
namespace HeatPulse
{
enum class Profile { Uniform, Ramp };

struct Schedule
{
	double on = 0, off = 0.1; // off == 0 leaves the heat on.
	Profile profile = Profile::Uniform;

	// The ramp runs from 0 to 1 along the normalized Z axis.
	SpaceTimeHeat::Problem Integrated(double centerZ, double length) const;
	PDESolver::HeatProblem Sampled(double centerZ, double length) const;
	double Cube(const Vector3d& point, double t, double diffusivity) const;
};
} // namespace HeatPulse
