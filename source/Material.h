#pragma once
#include "Texture.h"

// The texture is borrowed during OBJ sampling. Procedural color stays
// attached to the surface when the camera moves.
class Material
{
public:
	const Texture* texture = nullptr;
	bool clownfish = false;
	Color GetAlbedo(const Vector3f& p, const Vector2f& uv) const;
};
