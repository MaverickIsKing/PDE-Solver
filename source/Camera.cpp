#include "Camera.h"
#include <stdexcept>

void Camera::Initialize(const Vector3d& p, const Vector3d& target, const Vector3d& up,
                        double fov, double n, double f, int width, int height)
{
	const auto direction = target - p;
	const double perpendicular = glm::length(glm::cross(direction, up));
	if (!(width > 0 && height > 0 && n > 0 && f > n && std::isfinite(f) &&
	      fov > 0 && fov < glm::pi<double>() && perpendicular > 0 && std::isfinite(perpendicular)))
		throw std::invalid_argument("Invalid camera frustum or orientation.");

	// As in MaverickRenderer, NDC depth is [0,1] and image Y points down.
	// Apply the translation separately to reduce cancellation far from zero.
	const auto view = glm::lookAtLH(Vector3d(0), direction, up);
	const auto projection = glm::perspectiveFovLH_ZO(fov, double(width), double(height), n, f);
	const glm::dmat4 viewport(
	    width * 0.5, 0, 0, 0,
	    0, -height * 0.5, 0, 0,
	    0, 0, 1, 0,
	    width * 0.5, height * 0.5, 0, 1);
	SetProjection(viewport * projection * view, p, n, f);
}

void Camera::InitializePhoto(const Matrix3x3d& rotation, const Vector3d& translation,
                             double fx, double fy, double cx, double cy)
{
	// Extrinsics map object coordinates to R * p + t. Pass the principal
	// point in the same corner-based units as our ray and splat samplers.
	const auto gram = glm::transpose(rotation) * rotation - Matrix3x3d(1);
	if (!(fx > 0 && fy > 0 && std::isfinite(fx) && std::isfinite(fy) &&
	      std::isfinite(cx) && std::isfinite(cy) && std::isfinite(glm::length(translation)) &&
	      glm::determinant(rotation) > 0 &&
	      glm::length(gram[0]) + glm::length(gram[1]) + glm::length(gram[2]) < 1e-4))
		throw std::invalid_argument("Invalid camera calibration.");
	const glm::dmat4 intrinsic(fx, 0, 0, 0, 0, fy, 0, 0, cx, cy, 1, 1, 0, 0, -1e-4, 0);
	SetProjection(intrinsic * glm::dmat4(rotation), -glm::inverse(rotation) * translation, 1e-4, DBL_MAX);
}

void Camera::SetProjection(const glm::dmat4& combined, const Vector3d& p, double n, double f)
{
	const auto inverse = glm::inverse(combined);
	for (int i = 0; i < 4; ++i)
		for (int j = 0; j < 4; ++j)
			if (!std::isfinite(inverse[i][j]))
				throw std::invalid_argument("Singular camera projection.");
	mPosition = p;
	mNear = n;
	mFar = f;
	mCombinedMatrix = combined;
	mInvCombinedMatrix = inverse;
}

Ray Camera::GetRay(double x, double y) const
{
	if (!mNear || !std::isfinite(x) || !std::isfinite(y))
		throw std::invalid_argument("Initialize the camera and supply finite pixel coordinates.");
	const auto world = mInvCombinedMatrix * glm::dvec4(x, y, 0, 1);
	return {Vector3f(mPosition), Vector3f(glm::normalize(Vector3d(world) / world.w))};
}

// Differentiate the perspective divide so a projected Gaussian and a
// primary ray agree at the same subpixel. Keep view depth for sorting.
bool Camera::Project(const Vector3d& p, Vector3d& pixel, Vector3d& dx, Vector3d& dy) const
{
	if (!mNear)
		throw std::logic_error("Initialize the camera before projection.");
	const auto q = mCombinedMatrix * glm::dvec4(p - mPosition, 1);
	if (!(q.w > mNear && q.w < mFar))
		return false;
	pixel = {q.x / q.w, q.y / q.w, q.w};
	for (int j = 0; j < 3; ++j)
	{
		dx[j] = (mCombinedMatrix[j].x - pixel.x * mCombinedMatrix[j].w) / q.w;
		dy[j] = (mCombinedMatrix[j].y - pixel.y * mCombinedMatrix[j].w) / q.w;
	}
	return true;
}
