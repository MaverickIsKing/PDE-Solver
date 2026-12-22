#include "GaussianScene.h"
#include <stdexcept>

Matrix3x3d Gaussian::Covariance() const
{
	Matrix3x3d axes = glm::mat3_cast(glm::normalize(glm::dquat(rotation)));
	for (int i = 0; i < 3; ++i)
		axes[i] *= double(scale[i]);
	return axes * glm::transpose(axes);
}

size_t GaussianScene::Terms() const
{
	const size_t count = splats.empty() ? 0 : harmonics.size() / splats.size();
	if (count * splats.size() != harmonics.size() || (count && count != 3 && count != 8 && count != 15))
		throw std::invalid_argument("Expected complete SH bands of degree zero through three.");
	return count;
}

GaussianScene::Bounds GaussianScene::GetBounds() const
{
	Vector3d lo(DBL_MAX), hi(-DBL_MAX);
	double largest = 0;
	Terms();
	for (const auto& g : splats)
	{
		const double norm = glm::length(glm::dquat(g.rotation));
		if (!(norm > 0 && std::isfinite(norm) && g.opacity >= 0 && g.opacity <= 1 &&
		      g.scale.x > 0 && g.scale.y > 0 && g.scale.z > 0 &&
		      std::isfinite(glm::length(Vector3d(g.scale))) && std::isfinite(glm::length(Vector3d(g.center))) &&
		      std::isfinite(glm::length(Vector3d(g.dc))) && g.boundary >= 0 && g.boundary <= 1 &&
		      g.conductivity > 0 && std::isfinite(g.conductivity)))
			throw std::invalid_argument("Invalid Gaussian pose, coefficients or color.");
		if (g.Active())
		{
			lo = glm::min(lo, Vector3d(g.center));
			hi = glm::max(hi, Vector3d(g.center));
			largest = std::max(largest, double(std::max({g.scale.x, g.scale.y, g.scale.z})));
		}
	}
	if (largest == 0)
		throw std::invalid_argument("No active Gaussians. At least one needs opacity >= 0.02.");
	const Vector3d r = 0.5 * (hi - lo);
	const double extent = std::max({r.x, r.y, r.z});
	return {(hi + lo) * 0.5, extent > 0 ? extent : 3 * largest};
}

// Evaluate only the view-dependent part of the real 3DGS basis. A PDE
// modifies dc, so the edited image can reuse this part at a fixed pose.
Color GaussianScene::DirectionalColor(size_t id, const Vector3f& direction) const
{
	if (id >= splats.size())
		throw std::out_of_range("Invalid Gaussian index.");
	const size_t terms = Terms();
	if (!terms)
		return Color(0);
	const float x = direction.x, y = direction.y, z = direction.z;
	const float xx = x * x, yy = y * y, zz = z * z;
	const float basis[] = {
	    -0.48860251f * y, 0.48860251f * z, -0.48860251f * x,
	    1.09254843f * x * y, -1.09254843f * y * z, 0.31539157f * (2 * zz - xx - yy),
	    -1.09254843f * x * z, 0.54627422f * (xx - yy),
	    -0.59004359f * y * (3 * xx - yy), 2.89061144f * x * y * z,
	    -0.45704580f * y * (4 * zz - xx - yy), 0.37317633f * z * (2 * zz - 3 * xx - 3 * yy),
	    -0.45704580f * x * (4 * zz - xx - yy), 1.44530572f * z * (xx - yy),
	    -0.59004359f * x * (xx - 3 * yy)};
	Color color(0);
	for (size_t k = 0; k < terms; ++k)
		color += basis[k] * harmonics[id * terms + k];
	if (!std::isfinite(glm::length(Vector3d(color))))
		throw std::invalid_argument("Invalid directional color.");
	return color;
}
