#pragma once
#include "PDEProbes.h"

namespace HeatWalk
{
struct Probe
{
	Vector3d center;
	double radius;
	Vector3d GetLocalPosition(const Vector3d& p) const { return (p - center) / radius; }
	Vector3d World(const Vector3d& a) const { return center + radius * a; }
};
using Grid = PDEProbes::Grid<Probe>;

// Relative to uniform surface probability on the unit sphere.
inline double PoissonDensity(const Vector3d& a, const Vector3d& n)
{
	const double d = glm::length(n - a);
	return (1 - glm::dot(a, a)) / (d * d * d);
}
} // namespace HeatWalk
