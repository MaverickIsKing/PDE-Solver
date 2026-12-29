#include "HeatGaussian.h"
#include <stdexcept>

HeatGaussian::HeatGaussian(const PDESolver& solver, const PDESlice& slice, double normalizedDiffusivity)
{
	if (slice.points.empty())
		throw std::invalid_argument("Empty Gaussian slice.");
	// Keep the source inside concave meshes even when the box center
	// lies outside. Resolve ties in the slice's original pixel order.
	double best = -1;
	for (const auto& p : slice.points)
	{
		Vector3d nearest;
		const double distance = solver.GetBVH().ClosestPoint(p, nearest);
		if (distance > best)
		{
			mCenter = p;
			best = distance;
		}
	}
	const auto bounds = solver.GetBVH().GetBounds();
	const Vector3d extent = Vector3d(bounds.max) - Vector3d(bounds.min);
	const double length = 0.5 * std::max({extent.x, extent.y, extent.z});
	mLengthSquared = length * length;
	SetDiffusivity(normalizedDiffusivity);
	mVariance = 0.15 * 0.15 * length * length;
}

void HeatGaussian::SetDiffusivity(double normalizedDiffusivity)
{
	const double value = normalizedDiffusivity * mLengthSquared;
	if (!(value > 0) || !std::isfinite(value))
		throw std::invalid_argument("Invalid Gaussian diffusivity.");
	mDiffusivity = value;
}

double HeatGaussian::Exact(const Vector3d& p, double t) const
{
	const double spread = mVariance + 2 * mDiffusivity * t;
	const double ratio = mVariance / spread;
	return ratio * std::sqrt(ratio) * std::exp(-glm::dot(p - mCenter, p - mCenter) / (2 * spread));
}

PDESolver::HeatProblem HeatGaussian::Data() const
{
	return {[center = mCenter, variance = mVariance](const Vector3d& p) {
		        return std::exp(-glm::dot(p - center, p - center) / (2 * variance));
	        },
	        [source = *this](const Vector3d& foot, double t) { return source.Exact(foot, t); }};
}
