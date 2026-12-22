#pragma once

#include "Common.h"
#include <algorithm>
#include <cmath>
#include <random>

// Use a separate generator so rendering a frame cannot change a PDE solve. Drawing from the high 53 bits makes
// seeded runs independent of the library's implementation of uniform_real_distribution.
class PDESampler
{
private:
	std::mt19937_64 mGenerator;

	Vector3d GetDirection(double z)
	{
		const double phi = glm::two_pi<double>() * Random01();
		const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
		return {r * std::cos(phi), r * std::sin(phi), z};
	}

public:
	double Random01() { return static_cast<double>(mGenerator() >> 11) * 0x1.0p-53; }
	explicit PDESampler(std::uint64_t seed) : mGenerator(seed) {}
	Vector3d UniformSampleSphere() { return GetDirection(2.0 * Random01() - 1.0); }

	// Heat walks also sample when the particle leaves the unit ball and
	// where it is if time runs out first. See HeatSolver.cpp.
	double SampleHeatExitTime();
	double SampleHeatRadius(double time);
	// A smaller step inside a probe, conditioned on the shared exit n.
	Vector3d SampleProbeDirection(const Vector3d& a, double radius, const Vector3d& n);
	std::uint64_t NextSeed() { return mGenerator(); }

	// For |a| < 1 the first exit n on the unit sphere has density
	// (1-|a|^2)/|n-a|^3 relative to uniform surface probability.
	Vector3d SampleExit(const Vector3d& a)
	{
		const double r = glm::length(a);
		if (r == 0)
			return UniformSampleSphere();
		const Vector3d w = a / r;
		const Vector3d axis = std::abs(w.x) < 0.8 ? Vector3d(1, 0, 0) : Vector3d(0, 1, 0);
		const Vector3d u = glm::normalize(glm::cross(w, axis));
		const double b = 2 * Random01() - 1, t = 1 + r * b;
		// Invert the polar CDF. This equals (1+r^2-((1-r^2)/t)^2)/(2r)
		// with the small factor r cancelled before floating-point evaluation.
		const double z = (2 * b * (1 + r * r) + r * (3 + b * b + r * r * (b * b - 1))) / (2 * t * t);
		const Vector3d d = GetDirection(std::clamp(z, -1.0, 1.0));
		return u * d.x + glm::cross(w, u) * d.y + w * d.z;
	}
};
