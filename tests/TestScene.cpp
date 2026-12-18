#include "Scene.h"
#include "PDESolver.h"
#include <stdexcept>

// Trace a ray and solve on exactly the same transformed object. No camera,
// materials, XML scene or display are needed to test the shared framework.
int main(int argc, char** argv)
try
{
	if (argc != 2)
		throw std::invalid_argument("Pass the closed cube OBJ");
	Scene scene;
	auto* cube = scene.CreateSceneObject({3, -1, 2}, Vector3f(0), 2.0f);
	cube->CreatePrimitivesFromMesh(argv[1], true);
	const Ray ray{{3, -1, 2}, {1, 0, 0}};
	Intersection direct{}, octree{}, accelerated{};
	if (scene.Intersect(ray, direct) != cube)
		throw std::runtime_error("Missing scene intersection");
	scene.BuildOctree();
	if (scene.Intersect(ray, octree) != cube || std::abs(direct.t - octree.t) > 1e-5)
		throw std::runtime_error("Octree changed the ray hit");
	scene.BuildBVH();
	if (scene.Intersect(ray, accelerated) != cube || std::abs(direct.t - accelerated.t) > 1e-5)
		throw std::runtime_error("BVH changed the ray hit");

	const PDESolver solver(*cube);
	Vector3d nearest;
	solver.GetBVH().ClosestPoint({4, -1, 2}, nearest);
	if (glm::length(Vector3d(accelerated.position) - nearest) > 1e-6)
		throw std::runtime_error("Scene hit and PDE projection disagree");
	const PDESolver::Problem constant{[](const Vector3d&) { return 1.0; }};
	const auto result = solver.Solve(constant, {{3, -1, 2}}, {});
	if (result.paths == 0 || std::abs(result.values.at(0) - 1.0) > 1e-12)
		throw std::runtime_error("Unexpected solution on a scene object");

	// Heat walks start on the same transformed slice and use the same BVH.
	const auto slice = solver.MakeSlice(17, 3);
	const auto heat = solver.SolveHeat({constant.boundary, [](const Vector3d&, double) { return 1.0; }},
	                                   slice, {0.1, 0.1, 3, {PDESolver::WALK_ON_SPHERES, 4}});
	if (heat.frames.back().paths != slice.points.size() * 4 || heat.frames.back().values.at(0) != 1)
		throw std::runtime_error("Heat walks disagree with the transformed cube");
	return 0;
}
catch (const std::exception& e)
{
	std::cerr << e.what() << '\n';
	return 1;
}
