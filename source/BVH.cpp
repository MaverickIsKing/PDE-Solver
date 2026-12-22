#include "BVH.h"
#include "Ray.h"
#include "Scene.h"
#include "MemoryPool.h"
#include "Triangle.h"
#include <algorithm>
#include <limits>
#include <stdexcept>

static constexpr int MAX_PRIMITIVES_PER_NODE = 3;

BVH::BVH(Scene* pScene, Spliter spliter) : mSpliter(spliter)
{
	for (SceneObject* pSceneObject : pScene->GetSceneObjects())
	{
		const std::vector<Primitive*>& primitives = pSceneObject->GetPrimitives();
		mPrimitives.insert(mPrimitives.end(), primitives.begin(), primitives.end());
	}
	if (mPrimitives.empty())
		throw std::invalid_argument("Cannot build a BVH without primitives");
	mRoot = BuildNode(0, mPrimitives.size());
}

// PDE meshes reuse the renderer's spatial partition. Checking the boundary
// once here keeps the inner loop free of repeated dynamic type checks.
BVH::BVH(const SceneObject& boundary, Spliter spliter)
	: mPrimitives(boundary.GetPrimitives()), mSpliter(spliter), mTriangleBoundary(true)
{
	if (mPrimitives.empty() || mPrimitives.size() > std::numeric_limits<int>::max())
		throw std::invalid_argument("Invalid PDE triangle count");
	for (const auto* pPrimitive : mPrimitives)
	{
		const auto* pFace = dynamic_cast<const Triangle*>(pPrimitive);
		if (!pFace || !pFace->IsValidBoundaryFace())
			throw std::invalid_argument("PDE boundary requires finite, nondegenerate triangles");
	}
	mRoot = BuildNode(0, static_cast<int>(mPrimitives.size()));
}

BVH::~BVH()
{
	ReleaseNode(mRoot);
}

BVH::Node* BVH::BuildNode(int start, int count)
{
	void* mem = mNodePool.Allocate(sizeof(Node));
	Node* pNode = new (mem) Node();
	pNode->start = start;
	pNode->count = count;
	pNode->aabb = ComputePrimitivesBound(start, count);


	// childs
	if (count <= MAX_PRIMITIVES_PER_NODE)
	{
		return pNode;
	}

	// partition along which axis
	int axis = 0;
	Vector3f aabbSize = pNode->aabb.max - pNode->aabb.min;
	if (aabbSize.y > aabbSize.x)
	{
		axis = 1;
	}
	if (aabbSize.z > aabbSize[axis])
	{
		axis = 2;
	}

	if (mSpliter == MIDDLE_SPLIT)
	{
		float middle = (pNode->aabb.max[axis] + pNode->aabb.min[axis]) * 0.5f;
		auto split = std::partition(mPrimitives.begin() + start, mPrimitives.begin() + start + count, [axis, middle](const Primitive* pPrimitive) {
			float center = pPrimitive->GetCenter()[axis];
			return center < middle;
			});
		int leftCount = split - (mPrimitives.begin() + start);
		int rightCount = count - leftCount;
		if (leftCount > 0 && rightCount > 0)
		{
			pNode->pLeftChild = BuildNode(start, leftCount);
			pNode->pRightChild = BuildNode(start + leftCount, rightCount);
			return pNode;
		}
	}

	// first n elements partition
	{
		int leftCount = count / 2;
		std::nth_element(mPrimitives.begin() + start, mPrimitives.begin() + start + leftCount, mPrimitives.begin() + start + count, [axis](const Primitive* p1, const Primitive* p2) {
			Vector3f c1 = p1->GetCenter();
			Vector3f c2 = p2->GetCenter();
			return c1[axis] < c2[axis];
			});
		pNode->pLeftChild = BuildNode(start, leftCount);
		pNode->pRightChild = BuildNode(start + leftCount, count - leftCount);
	}
	return pNode;
}

AABB BVH::ComputePrimitivesBound(int start, int count) const
{
	AABB aabb;
	for (int i = start; i < start + count; i++)
	{
		const Primitive* pPrimitive = mPrimitives[i];
		AABB bounds = pPrimitive->GetBounds();
		aabb.max = glm::max(aabb.max, bounds.max);
		aabb.min = glm::min(aabb.min, bounds.min);
	}
	return aabb;
}

Primitive* BVH::RayIntersect(Ray ray, Intersection& isect) const
{
	return RayNodeIntersect(mRoot, ray, isect);
}

Primitive* BVH::RayNodeIntersect(Node* pNode, Ray& ray, Intersection& isect) const
{
	if (!RayAabbIntersect(ray, pNode->aabb))
	{
		return nullptr;
	}
	// leaf
	if (pNode->pLeftChild == nullptr && pNode->pRightChild == nullptr)
	{
		Primitive* pHit = nullptr;
		for (int i = pNode->start; i < pNode->start + pNode->count; i++)
		{
			Primitive* pPrimitive = mPrimitives[i];
			if (pPrimitive->Intersect(ray, isect))
			{
				ray.maxt = isect.t;
				pHit = pPrimitive;
			}
		}
		return pHit;
	}
	// middle
	Primitive* pLeftHit = RayNodeIntersect(pNode->pLeftChild, ray, isect);
	Primitive* pRightHit = RayNodeIntersect(pNode->pRightChild, ray, isect);
	if (pRightHit)
	{
		return pRightHit;
	}
	return pLeftHit;
}

void BVH::ReleaseNode(Node* pNode)
{
	if (pNode->pLeftChild)
	{
		ReleaseNode(pNode->pLeftChild);
	}
	if (pNode->pRightChild)
	{
		ReleaseNode(pNode->pRightChild);
	}

	pNode->~Node();
}

// PDE nearest-point query. The distance to a box is a lower bound for every
// triangle it contains, so visiting the nearer child first prunes more work.
double BVH::ClosestPoint(const Vector3d& p, Vector3d& nearest) const
{
	if (!mTriangleBoundary)
		throw std::logic_error("ClosestPoint requires a triangle boundary BVH");
	double best2 = std::numeric_limits<double>::infinity();
	ClosestNode(mRoot, p, best2, nearest);
	return std::sqrt(best2);
}

void BVH::ClosestNode(const Node* pNode, const Vector3d& p, double& best2, Vector3d& nearest) const
{
	if (!pNode->pLeftChild)
	{
		for (int i = pNode->start; i < pNode->start + pNode->count; ++i)
		{
			const auto* pFace = static_cast<const Triangle*>(mPrimitives[i]);
			const Vector3d q = pFace->ClosestPoint(p);
			const double d2 = glm::dot(q - p, q - p);
			if (d2 < best2)
			{
				best2 = d2;
				nearest = q;
			}
		}
		return;
	}

	const auto distance2 = [&](const AABB& box) {
		const Vector3d d = glm::clamp(p, Vector3d(box.min), Vector3d(box.max)) - p;
		return glm::dot(d, d);
	};
	const Node* pNear = pNode->pLeftChild;
	const Node* pFar = pNode->pRightChild;
	double da = distance2(pNear->aabb);
	double db = distance2(pFar->aabb);
	if (da > db)
	{
		std::swap(pNear, pFar);
		std::swap(da, db);
	}
	if (da < best2)
		ClosestNode(pNear, p, best2, nearest);
	if (db < best2)
		ClosestNode(pFar, p, best2, nearest);
}

// PDE domain membership needs every ray crossing, including those behind
// the first hit that RayIntersect would keep for shading.
bool BVH::Contains(const Vector3d& p) const
{
	if (!mTriangleBoundary)
		throw std::logic_error("Contains requires a triangle boundary BVH");
	return OddCrossings(mRoot, p);
}

bool BVH::OddCrossings(const Node* pNode, const Vector3d& p) const
{
	const AABB& box = pNode->aabb;
	if (p.x >= box.max.x || p.y < box.min.y || p.y > box.max.y || p.z < box.min.z || p.z > box.max.z)
		return false;
	if (pNode->pLeftChild)
		return OddCrossings(pNode->pLeftChild, p) != OddCrossings(pNode->pRightChild, p);

	bool odd = false;
	for (int i = pNode->start; i < pNode->start + pNode->count; ++i)
		odd ^= static_cast<const Triangle*>(mPrimitives[i])->CrossesPositiveX(p);
	return odd;
}
