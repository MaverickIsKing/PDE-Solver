#include "GaussianScene.h"
#include "PDESampler.h"
#include "SceneObject.h"
#include "Triangle.h"
#include "Material.h"
#include "BVH.h"
#include "Light.h"
#include "PDEThreads.h"
#include <array>
#include <map>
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
// modifies dc, so this term is shared by the original and field views.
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

// A training-free input for the bundled meshes. Pick triangles by world
// area and reject crowded samples to keep the tangential spacing regular.
GaussianScene GaussianScene::SampleMesh(const SceneObject& object, size_t count)
{
	if (count == 0 || count > 1000000)
		throw std::invalid_argument("Choose 1 to 1000000 surface Gaussians.");
	std::vector<double> cumulative;
	std::vector<const Triangle*> faces;
	double area = 0;
	for (const auto* primitive : object.GetPrimitives())
	{
		const auto* face = dynamic_cast<const Triangle*>(primitive);
		if (!face || !face->IsValidBoundaryFace() || !(face->getArea() > 0))
			throw std::invalid_argument("Gaussian surface sampling needs nondegenerate triangles.");
		area += face->getArea();
		cumulative.push_back(area);
		faces.push_back(face);
	}
	if (!(area > 0) || !std::isfinite(area))
		throw std::invalid_argument("No finite triangle surface to sample.");

	const double spacing = std::sqrt(area / count);
	const double separation = 0.68 * spacing;
	const Vector3d origin(object.GetBounds().min);
	using Cell = std::array<int, 3>;
	std::map<Cell, std::vector<Vector3f>> cells;
	GaussianScene scene;
	scene.splats.reserve(count);
	// Changing the PDE seed must leave the scene and graph unchanged.
	PDESampler sampler(7241);
	const Material neutral;
	const auto& material = object.GetMaterial() ? *object.GetMaterial() : neutral;
	for (size_t tries = 0; scene.splats.size() < count; ++tries)
	{
		if (tries == count * 64)
			throw std::runtime_error("Could not distribute splats. Check for duplicate or overlapping faces.");
		const auto it = std::lower_bound(cumulative.begin(), cumulative.end(), area * sampler.Random01());
		const double r = std::sqrt(sampler.Random01()), v = sampler.Random01();
		Gaussian g;
		Vector3f n;
		const Vector3f barycentric(1 - r, r * (1 - v), r * v);
		const auto* face = faces[it - cumulative.begin()];
		face->SampleSurface(barycentric, g.center, n);

		const Vector3d cell = (Vector3d(g.center) - origin) / separation;
		if (!(glm::length(cell) < 1e9))
			throw std::runtime_error("Mesh extent is too large for the sampling distance.");
		const int x = int(cell.x), y = int(cell.y), z = int(cell.z);
		bool crowded = false;
		for (int i = x - 1; !crowded && i <= x + 1; ++i)
			for (int j = y - 1; !crowded && j <= y + 1; ++j)
				for (int k = z - 1; !crowded && k <= z + 1; ++k)
				{
					const auto bin = cells.find({i, j, k});
					if (bin != cells.end())
						for (const auto& p : bin->second)
							if (glm::distance(p, g.center) < separation)
								crowded = true;
				}
		if (crowded)
			continue;
		cells[{x, y, z}].push_back(g.center);

		const Vector3f axis = std::abs(n.y) < 0.9f ? Vector3f(0, 1, 0) : Vector3f(1, 0, 0);
		const Vector3f tangent = glm::normalize(glm::cross(axis, n));
		g.rotation = glm::normalize(glm::quat_cast(Matrix3x3(tangent, glm::cross(n, tangent), n)));
		g.scale = float(spacing) * Vector3f(0.76f, 0.70f, 0.10f);
		g.opacity = 0.97f;
		const auto albedo = material.GetAlbedo(g.center, face->GetTexCoord(barycentric));
		g.dc = (albedo - Color(0.5f)) / Gaussian::C0;
		scene.splats.push_back(g);
	}
	return scene;
}

GaussianScene GaussianScene::FromMesh(const SceneObject& object, size_t count, unsigned workers)
{
	if (!workers) throw std::invalid_argument("Use at least one worker for surface lighting.");
	auto scene = SampleMesh(object, count);
	// Convert texture RGB to linear light, shade against the original
	// triangles, and encode the final color in the constant SH term.
	const BVH acceleration(object);
	const EnvironmentLight light;
	const float offset = 0.00005f * float(scene.GetBounds().radius);
	PDEThreads::Run(scene.splats.size(), workers, [&](size_t i) {
		auto& g = scene.splats[i];
		const Color illumination = light.GetIrradiance(acceleration, g.center, g.rotation, offset);
		const auto linear = glm::pow(glm::max(g.BaseColor(), Color(0)), Color(2.2f)) * illumination;
		const Color rgb = glm::pow(glm::clamp(linear, Color(0), Color(1)), Color(1.0f / 2.2f));
		g.dc = (rgb - Color(0.5f)) / Gaussian::C0;
	});
	return scene;
}
