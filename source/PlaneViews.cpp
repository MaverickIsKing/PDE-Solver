#include "GaussianCapture.h"
#include "BVH.h"
#include "Material.h"
#include "PDEThreads.h"
#include "Texture.h"
#include <stdexcept>

namespace
{
// A controlled target, independent of the splat renderer. Trace the
// original triangles and shade the intersections under a fixed studio key.
Color Sample(const BVH& bvh, const Material& material, const Ray& ray)
{
	Intersection hit;
	if (!bvh.RayIntersect(ray, hit)) return Color(0);
	const auto albedo = material.GetAlbedo(hit.position, hit.uv);
	const Vector3f n = glm::faceforward(hit.shadingNormal, ray.d, hit.normal);
	const auto light = glm::normalize(Vector3f(-0.46f, 1, 0.55f));
	float direct = glm::max(0.0f, glm::dot(n, light));
	Intersection shadow;
	if (direct > 0 && bvh.RayIntersect({hit.position, light, 0.0002f}, shadow)) direct = 0;
	const auto sky = glm::mix(Color(0.15f, 0.11f, 0.09f), Color(0.36f, 0.43f, 0.52f), 0.5f + 0.5f * n.y);
	const auto reflection = glm::reflect(ray.d, n);
	const float gloss = std::pow(std::max(0.0f, glm::dot(reflection, light)), 32.0f);
	const float rim = std::pow(1.0f - std::clamp(-glm::dot(n, ray.d), 0.0f, 1.0f), 4.0f);
	// The canopy swatch uses a dark sky reflection. The moving highlight
	// is deliberately absent from the view-independent splat model.
	const bool glass = albedo.b > 0.65f && albedo.r < 0.2f;
	const auto band = glm::smoothstep(0.44f, 0.52f, reflection.y)
	                * (1 - glm::smoothstep(0.65f, 0.78f, reflection.y));
	const auto paint = glm::pow(albedo, Color(2.2f)) * (sky + direct * Color(0.79f, 0.69f, 0.56f));
	const auto surface = glass ? paint * (0.12f + 0.75f * glm::smoothstep(-0.1f, 0.6f, reflection.y)) : paint;
	const auto linear = surface + 0.46f * gloss * direct + rim * Color(0.15f, 0.19f, 0.25f)
	                  + band * (glass ? Color(0.36f, 0.6f, 0.8f) : Color(0.018f));
	return glm::pow(glm::clamp(linear, Color(0), Color(1)), Color(1.0f / 2.2f));
}

std::vector<GaussianCapture::View> Cameras(bool training)
{
	using namespace GaussianCapture;
	std::vector<View> views;
	const auto add = [&](int yaw, int pitch) {
		const double a = glm::radians(double(yaw)), b = glm::radians(double(pitch));
		const Vector3d direction(std::cos(a) * std::cos(b), std::sin(b), std::sin(a) * std::cos(b));
		auto& view = views.emplace_back();
		view.id = std::to_string(yaw) + " / " + std::to_string(pitch);
		const Vector3d center(0, 0.02, -0.04);
		view.camera.Initialize(center + 10.0 * direction, center, Vector3d(0, 1, 0),
		                       glm::radians(36.0), 0.1, 30, SIZE, SIZE);
		view.rgb.resize(SIZE * SIZE);
	};
	if (training)
	{
		for (int yaw = 0; yaw < 360; yaw += 45)
		{
			add(yaw, 18);
			add(yaw + 22, 52);
		}
		add(90, -48);
		add(270, -48);
	}
	else
	{
		add(143, 29);
		add(113, 16);
		add(68, 34);
		add(18, 24);
		add(215, 38);
		add(312, 63);
	}
	return views;
}
} // namespace

std::vector<GaussianCapture::View> GaussianCapture::LoadPlaneTest(const std::filesystem::path& directory)
{
	auto views = Cameras(false);
	for (size_t i = 0; i < views.size(); ++i)
	{
		const auto image = Texture::CreateFromFile(directory / ("plane-" + std::to_string(i) + ".bmp"));
		if (image.Width() != SIZE || image.Height() != SIZE)
			throw std::runtime_error("Unexpected plane reference dimensions.");
		for (int y = 0; y < SIZE; ++y)
			for (int x = 0; x < SIZE; ++x)
				views[i].rgb[y * SIZE + x] = image.GetPixel(x, y);
	}
	return views;
}

std::vector<GaussianCapture::View> GaussianCapture::PlaneViews(const SceneObject& object, Split split, unsigned workers)
{
	if (!workers || !object.GetMaterial())
		throw std::invalid_argument("The plane needs a surface material and a positive worker count.");
	const BVH bvh(object);
	const bool training = split == Split::TRAIN;
	auto views = Cameras(training);
	// One primary per training pixel. Independently supersample each
	// reference pixel on a regular grid, with no camera or color jitter.
	const int rate = training ? 1 : 2;
	PDEThreads::Run(views.size() * SIZE, workers, [&](size_t row) {
		auto& view = views[row / SIZE];
		const int y = int(row % SIZE);
		for (int x = 0; x < SIZE; ++x)
		{
			Color sum(0);
			for (int j = 0; j < rate; ++j)
				for (int i = 0; i < rate; ++i)
					sum += Sample(bvh, *object.GetMaterial(), view.camera.GetRay(x + (i + 0.5) / rate, y + (j + 0.5) / rate));
			view.rgb[y * SIZE + x] = sum / float(rate * rate);
		}
	});
	return views;
}
