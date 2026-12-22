#pragma once
// The camera, graph solver and splat projection share these renderer types.
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>
#include <glm/ext.hpp>

using Vector3f = glm::vec3;
// Accumulate walk and projection weights in double precision.
using Vector3d = glm::dvec3;
using Matrix3x3d = glm::dmat3;
using Vector2i = glm::ivec2;
using Color = glm::vec3;
