#pragma once
#include "Common.h"
class BVH;

// A small daylight environment for OBJ previews. Trained splats already
// contain their lighting and bypass this pass.
class EnvironmentLight
{
public:
	Color Sample(const Vector3f& w) const;
	Color GetIrradiance(const BVH& scene, const Vector3f& p, const glm::quat& frame, float offset) const;
};
