#pragma once
#include "SceneObject.h"

class BVH;
class Octree;

// The scene owns the transformed objects. Rays can query the whole scene,
// while a PDE uses one closed triangle object as its domain.
class Scene
{
public:
	Scene() = default;
	Scene(const Scene&) = delete;
	Scene& operator=(const Scene&) = delete;
	~Scene();

	SceneObject* CreateSceneObject(const Vector3f& position, const Vector3f& euler, float scale);
	const std::vector<SceneObject*>& GetSceneObjects() const { return mSceneObjects; }
	AABB GetBounds() const;
	void BuildOctree();
	void BuildBVH();
	SceneObject* Intersect(Ray ray, Intersection& isect) const;

private:
	void ClearAcceleration();
	std::vector<SceneObject*> mSceneObjects;
	Octree* mOctree = nullptr;
	BVH* mBVH = nullptr;
};
