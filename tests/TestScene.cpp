#include "Scene.h"
#include "PDESolver.h"
#include <memory>
#include <stdexcept>

// Exercise the original XML, material and intersection path without a display.
// The PDE solve must reuse the transformed Spot object already held by Scene.
int main(int argc, char** argv)
try
{
	if (argc != 2)
		throw std::invalid_argument("Pass the Cornell box XML path");
	std::unique_ptr<Scene> pScene(Scene::LoadSceneFromXML(argv[1], 64, 48));
	if (!pScene || pScene->GetLights().empty())
		throw std::runtime_error("Failed to load the Cornell box");

	// Check the camera ray before and after enabling the renderer's mixed BVH.
	const Ray ray = pScene->GetCamera().GetRay(32, 24);
	Intersection direct, accelerated;
	SceneObject* pHit = pScene->Intersect(ray, direct);
	pScene->BuildBVH();
	if (!pHit || !pHit->GetMaterial() || pScene->Intersect(ray, accelerated) != pHit ||
	    std::abs(direct.t - accelerated.t) > 1e-5f)
		throw std::runtime_error("Camera ray disagrees with the renderer BVH");

	const Material* pWood = pScene->GetMaterial("M_CookTorrance_Ball2");
	for (const SceneObject* pObject : pScene->GetSceneObjects())
	{
		if (!pWood || pObject->GetMaterial() != pWood)
			continue;

		// The mesh origin lies inside Spot. Transform it just as Triangle does.
		const Vector3d center(pObject->GetObjectToWorld() * Vector4f(0, 0, 0, 1));
		const PDESolver solver(*pObject);
		if (!solver.GetBVH().Contains(center))
			throw std::runtime_error("Spot transform missing from PDE boundary");
		const PDESolver::Problem constant{[](const Vector3d&) { return 1.0; }};
		const auto result = solver.Solve(constant, {center}, {});
		if (result.paths == 0 || std::abs(result.values.at(0) - 1.0) > 1e-12)
			throw std::runtime_error("Unexpected solution on the scene mesh");
		return 0;
	}
	throw std::runtime_error("Spot was not found in the renderer scene");
}
catch (const std::exception& error)
{
	std::cerr << error.what() << '\n';
	return 1;
}
