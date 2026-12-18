#include "Scene.h"
#include "BVH.h"
#include "Octree.h"
#include <stdexcept>

void Scene::ClearAcceleration()
{
	delete mOctree;
	mOctree = nullptr;
	delete mBVH;
	mBVH = nullptr;
}

Scene::~Scene()
{
	ClearAcceleration();
	for (SceneObject* object : mSceneObjects)
		delete object;
}

SceneObject* Scene::CreateSceneObject(const Vector3f& position, const Vector3f& euler, float scale)
{
	// A new object invalidates the old spatial index.
	ClearAcceleration();
	mSceneObjects.push_back(new SceneObject(position, euler, scale));
	return mSceneObjects.back();
}

AABB Scene::GetBounds() const
{
	AABB aabb;
	for (const SceneObject* object : mSceneObjects)
	{
		const AABB bounds = object->GetBounds();
		aabb.min = glm::min(aabb.min, bounds.min);
		aabb.max = glm::max(aabb.max, bounds.max);
	}
	return aabb;
}

void Scene::BuildOctree()
{
	if (mSceneObjects.empty())
		throw std::logic_error("Cannot build an empty scene");
	ClearAcceleration();
	mOctree = new Octree(this);
}

void Scene::BuildBVH()
{
	if (mSceneObjects.empty())
		throw std::logic_error("Cannot build an empty scene");
	ClearAcceleration();
	mBVH = new BVH(this, BVH::MIDDLE_SPLIT);
}

SceneObject* Scene::Intersect(Ray ray, Intersection& isect) const
{
	if (mOctree || mBVH)
	{
		Primitive* hit = mOctree ? mOctree->RayIntersect(ray, isect) : mBVH->RayIntersect(ray, isect);
		return hit ? hit->GetSceneObject() : nullptr;
	}
	SceneObject* hit = nullptr;
	for (auto* object : mSceneObjects)
		if (object->Intersect(ray, isect))
		{
			ray.maxt = isect.t;
			hit = object;
		}
	return hit;
}
