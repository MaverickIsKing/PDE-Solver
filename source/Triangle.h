#pragma once
#include "Primitive.h"

class Triangle : public Primitive {
public:
	Triangle(SceneObject* pSceneObject, const Vector3f positions[], const Vector2f uvs[], const Vector3f normals[]);

	virtual bool Intersect(Ray ray, Intersection& isect) const override;

	virtual void Sample(Vector3f& p, Vector3f& normal, float& pdf) const override;

	// Interpolate an oriented surface sample for the Gaussian scene.
	void SampleSurface(const Vector3f& barycentric, Vector3f& p, Vector3f& normal) const;

	Vector2f GetTexCoord(const Vector3f& b) const
	{
		return b.x * mTexCoords[0] + b.y * mTexCoords[1] + b.z * mTexCoords[2];
	}

	virtual AABB GetBounds() const override;
	virtual Vector3f GetCenter() const override;

	// PDE geometry uses the actual world-space vertices, independent of shading normals.
	bool IsValidBoundaryFace() const;
	Vector3d ClosestPoint(const Vector3d& p) const;
	bool CrossesPositiveX(const Vector3d& p) const;

private:
	// vertices in world coord
	Vector3f mPositions[3];
	Vector3f mNormals[3]; // normals of the 3 vertices
	Vector2f mTexCoords[3];
	Vector3f mNormal;
	Vector3f mTangent; // tangent wrt du
};
