#pragma once
#include "Common.h"

// Sphere exit weights for -Delta u + k^2 u = 0 in three dimensions.
namespace PDEKernel
{
// A walk starting at the center retains z/sinh(z), z = k*radius.
// Work in logs so a reused exit can discard the attenuation before it.
inline double LogCenterWeight(double z)
{
	if (z < 0.01)
	{
		const double z2 = z * z;
		return -z2 * (1.0 / 6 - z2 * (1.0 / 180 - z2 / 2835));
	}
	if (z > 40)
		return std::log(z) + std::log(2.0) - z;
	return std::log(z / std::sinh(z));
}

// A degree-l harmonic at local radius r gains a factor F_l(z*r)/F_l(z).
// F_l is the regular modified spherical Bessel function with its leading
// power removed and F_l(0) = 1. Sum the difference directly for weak absorption.
// Probe placement keeps z <= 2, so the positive series converges rapidly.
inline double RadialLoss(int degree, double z2, double r2)
{
	double sum = 1, difference = 0, term = 1, power = 1;
	for (int j = 1; term > 1e-16; ++j)
	{
		term *= z2 / (2 * j * (2 * degree + 2 * j + 1));
		power *= r2;
		sum += term;
		difference += term * (1 - power);
	}
	return difference / sum;
}

// Keep sampling from the ordinary Poisson density P. Correct the incoming
// walk by the screened density divided by P. The outgoing sample is still
// reusable with the original inverse density. Here |a| <= 0.6, so l = 56
// leaves a negligible tail. The recurrence evaluates |a|^l P_l(cos theta).
inline double LogExitWeight(double z2, const Vector3d& a, const Vector3d& n, double invPdf)
{
	const double r2 = glm::dot(a, a), projection = glm::dot(a, n);
	double previous = 0, current = 1, loss = 0;
	for (int l = 0; l <= 56; ++l)
	{
		loss += (2 * l + 1) * current * RadialLoss(l, z2, r2);
		const double next = ((2 * l + 1) * projection * current - l * r2 * previous) / (l + 1);
		previous = current;
		current = next;
	}
	return std::log1p(-loss * invPdf);
}
} // namespace PDEKernel
