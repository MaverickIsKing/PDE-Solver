#pragma once
#include "Ray.h"

// MaverickRenderer's left-handed perspective camera, shared by ray queries
// and forward projection. Use doubles for thin, rotated Gaussian ellipses.
class Camera
{
public:
	void Initialize(const Vector3d& p, const Vector3d& target, const Vector3d& up,
	                double fov, double n, double f, int width, int height);
	Ray GetRay(double x, double y) const;
	bool Project(const Vector3d& p, Vector3d& pixel, Vector3d& dx, Vector3d& dy) const;
	const Vector3d& GetPosition() const { return mPosition; }

private:
	Vector3d mPosition{0};
	glm::dmat4 mCombinedMatrix{1}, mInvCombinedMatrix{1};
	double mNear = 0, mFar = 0;
};
