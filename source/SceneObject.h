#pragma once
#include "Ray.h"
#include "Primitive.h"
#include "MemoryPool.h"
#include <vector>

class Material;

class SceneObject {
public:
	SceneObject(const Vector3f& position, const Vector3f& euler, float scale) : mEmissive(0.0f) {
		mObjectToWorld = MakeWorldTransform(position, euler, scale);
		mWorldToObject = glm::inverse(mObjectToWorld);
	}

	virtual ~SceneObject();

	//void AddPrimitive(Primitive* primitive) { mPrimitives.push_back(primitive); }

	bool Intersect(Ray ray, Intersection& isect) const;

	Matrix4x4 GetObjectToWorld() const { return mObjectToWorld; }
	Matrix4x4 GetWorldToObject() const { return mWorldToObject; }

	template<typename T, typename...Args>
	T* CreatePrimitive(Args&&... args) {
		void* mem = mPrimitivePool.Allocate(sizeof(T));
		T* primitive = new(mem) T(this, std::forward<Args>(args)...);
		mPrimitives.push_back(primitive);
		return primitive;
	}

	void SetMaterial(Material* pMaterial) { m_pMaterial = pMaterial; }
	Material* GetMaterial() const { return m_pMaterial; }

	void SetEmissive(const Color& emissive) { mEmissive = emissive; }
	Color GetEmissive() const { return mEmissive; }

	void Sample(Vector3f& p, Vector3f& normal, float& pdf);

	// Open surfaces are fine for rendering. PDE walks require a closed boundary.
	void CreatePrimitivesFromMesh(const std::string& meshFilePath, bool requireClosed = false);

	AABB GetBounds() const;

	const std::vector<Primitive*>& GetPrimitives() const { return mPrimitives; }

private:
	Matrix4x4 mObjectToWorld;
	Matrix4x4 mWorldToObject;

	Material* m_pMaterial = nullptr;

	// A scene object can outlive several solver instances. Its primitives
	// stay at fixed addresses until this object releases its own pool.
	MemoryPool mPrimitivePool;
	std::vector<Primitive*> mPrimitives;

	Color mEmissive;
};