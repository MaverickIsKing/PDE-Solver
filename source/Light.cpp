#include "Light.h"
#include "BVH.h"
#include <array>

// Follow MaverickRenderer's direction-to-radiance convention. A warm
// ground and cooler sky provide fill on both sides of a curved object.
Color EnvironmentLight::Sample(const Vector3f& w) const
{
	const float t = std::clamp(0.5f + 1.3f * w.y, 0.0f, 1.0f);
	return glm::mix(Color(0.21f, 0.16f, 0.13f), Color(0.38f, 0.48f, 0.60f), t);
}

Color EnvironmentLight::GetIrradiance(const BVH& scene, const Vector3f& p, const glm::quat& frame, float offset) const
{
	const auto n = frame * Vector3f(0, 0, 1);
	const auto visible = [&](const Vector3f& w) {
		Intersection hit;
		return !scene.RayIntersect({p + n * offset, w, offset}, hit);
	};
	// A fixed cosine-weighted hemisphere makes the baked color independent
	// of the solver seed and the order in which workers claim splats.
	static const auto directions = [] {
		std::array<Vector3f, 24> hemisphere;
		for (size_t i = 0; i < hemisphere.size(); ++i)
		{
			const float u = (i + 0.5f) / hemisphere.size(), a = i * 2.39996323f;
			hemisphere[i] = {std::sqrt(u) * std::cos(a), std::sqrt(u) * std::sin(a), std::sqrt(1 - u)};
		}
		return hemisphere;
	}();
	Color fill(0);
	for (const auto& local : directions)
	{
		const auto w = frame * local;
		if (visible(w)) fill += Sample(w);
	}
	// Integrate the warm key over a small disk for soft cast shadows.
	float direct = 0;
	for (int i = 0; i < 8; ++i)
	{
		const float a = i * 2.39996323f, r = 0.09f * std::sqrt(i + 0.5f);
		const auto w = glm::normalize(Vector3f(0.72f + r * std::cos(a), 1.0f, -0.38f + r * std::sin(a)));
		const float cosine = glm::dot(n, w);
		if (cosine > 0 && visible(w)) direct += cosine;
	}
	return Color(0.035f) + fill / float(directions.size()) + Color(0.61f, 0.55f, 0.46f) * (direct / 8);
}
