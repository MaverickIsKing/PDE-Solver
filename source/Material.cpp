#include "Material.h"

Color Material::GetAlbedo(const Vector3f& p, const Vector2f& uv) const
{
	const Color texel = texture ? texture->Sample(uv) : Color(0.90f, 0.90f, 0.88f);
	if (!clownfish) return texel;

	// Blub's local +Z points to its nose. Keep the eye highlights and
	// the scale of the original muzzle, and tint the underside warm gold.
	const float x = std::abs(p.x), y = p.y, z = p.z;
	if (z > 0.55f && y > 0.11f && (texel.b < 0.54f || texel.r > 0.67f)) return texel;
	const Color ink(0.075f, 0.066f, 0.060f), ivory(1.0f, 0.995f, 0.94f);
	const Color orange = glm::mix(Color(1.0f, 0.56f, 0.075f), Color(1.0f, 0.285f, 0.025f),
	                              glm::smoothstep(-0.48f, 0.18f, y));
	if (z > 0.83f && texel.r > 0.55f) return Color(1, 0.64f, 0.36f);

	// Keep the fins orange with charcoal borders. The UV map distinguishes
	// the pectoral fins from the body underneath them.
	if (z < -1.06f || (x < 0.19f && y > 0.12f && texel.r > 0.54f) ||
	    (x > 0.38f && y < 0 && texel.b < 0.62f))
	{
		float edge = 0;
		if (z < -1.06f)
			edge = z + 1.57f + 0.26f * y + 1.1f * y * y;
		else if (x < 0.19f)
			edge = 1.14f + 0.85f * z - y;
		else
			edge = std::min(0.72f - x, y + 0.67f);
		return glm::mix(ink, orange, glm::smoothstep(0.046f, 0.075f, edge));
	}

	// Three curved white bands follow the taper of the body. The outline
	// is also a useful high-contrast feature for the graph restoration test.
	const float head = std::abs(z - 0.40f - 0.066f * std::sin(6 * y)) - 0.102f;
	const float body = std::abs(z + 0.23f + 0.06f * std::sin(6 * y)) - 0.113f - 0.043f * std::cos(7 * y);
	const float tail = std::abs(z + 0.798f - 0.048f * std::cos(8 * y)) - 0.056f;
	const float d = std::min({head, body, tail});
	const Color stripe = glm::mix(ivory, ink, glm::smoothstep(-0.009f, 0.009f, d));
	return glm::mix(stripe, orange, glm::smoothstep(0.034f, 0.050f, d));
}
