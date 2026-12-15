#pragma once
#include "SceneObject.h"
#include "Primitive.h"

class Scene;

class BVH
{
public:
	enum Spliter
	{
		// slice the aabb in the middle
		MIDDLE_SPLIT,
		// partition into two aabb with equal number
		EQUAL_SPLIT
	};

	struct Node
	{
		AABB aabb;
		int start;
		int count;

		Node* pLeftChild = nullptr;
		Node* pRightChild = nullptr;
	};

public:
	BVH(Scene* pScene, Spliter spliter);
	// PDE meshes borrow a closed triangle boundary, without a camera or lights.
	explicit BVH(const SceneObject& boundary, Spliter spliter = EQUAL_SPLIT);
	BVH(const BVH&) = delete;
	BVH& operator=(const BVH&) = delete;
	~BVH();
	Primitive* RayIntersect(Ray ray, Intersection& isect) const;

	// PDE queries use world coordinates. ClosestPoint returns the distance
	// and writes the boundary point. Test Contains away from the boundary.
	double ClosestPoint(const Vector3d& p, Vector3d& nearest) const;
	bool Contains(const Vector3d& p) const;
	AABB GetBounds() const { return mRoot->aabb; }
private:
	Node* BuildNode(int start, int count);
	AABB ComputePrimitivesBound(int start, int count) const;
	Primitive* RayNodeIntersect(Node* pNode, Ray& ray, Intersection& isect) const;
	// PDE traversal keeps per-query state on the caller's stack.
	void ClosestNode(const Node* pNode, const Vector3d& p, double& best2, Vector3d& nearest) const;
	bool OddCrossings(const Node* pNode, const Vector3d& p) const;
	static void ReleaseNode(Node* pNode);

	// Each tree owns its node storage, so repeated solves can release it.
	MemoryPool mNodePool;
	Node* mRoot = nullptr;
	std::vector<Primitive*> mPrimitives;
	Spliter mSpliter;
	bool mTriangleBoundary = false; // Only the PDE constructor validates every leaf.
};
