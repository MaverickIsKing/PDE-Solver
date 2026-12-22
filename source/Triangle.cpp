#include "Triangle.h"
#include "SceneObject.h"

Triangle::Triangle(SceneObject* pSceneObject, const Vector3f positions[], const Vector2f uvs[], const Vector3f normals[]) : Primitive(pSceneObject) {
	Matrix4x4 worldMatrix = m_pSceneObject->GetObjectToWorld();

	for (int i = 0; i < 3; i++)
	{
		mPositions[i] = Vector3f(worldMatrix * Vector4f(positions[i], 1.0f));
		mTexCoords[i] = uvs[i];
	}

	Vector3f edge1 = mPositions[1] - mPositions[0];
	Vector3f edge2 = mPositions[2] - mPositions[0];
	mNormal = glm::normalize(glm::cross(edge1, edge2));
	mArea = 0.5f * glm::length(glm::cross(edge1, edge2));

	// dp / du
	float du1 = mTexCoords[1].x - mTexCoords[0].x;
	float dv1 = mTexCoords[1].y - mTexCoords[0].y;
	float du2 = mTexCoords[2].x - mTexCoords[0].x;
	float dv2 = mTexCoords[2].y - mTexCoords[0].y;

	float det = du1 * dv2 - du2 * dv1;
	if (fabs(det) < 1e-10f)
	{
		mTangent = Vector3f(1.0f, 0.0f, 0.0f);
	}
	else
	{
		mTangent = glm::normalize((dv2 * edge1 - dv1 * edge2) / det);
	}

	for (int i = 0; i < 3; i++)
	{
		if (glm::dot(normals[i], normals[i]) < 1e-8f)
		{
			mNormals[i] = mNormal;
		}
		else
		{
			mNormals[i] = glm::normalize(Vector3f(worldMatrix * Vector4f(normals[i], 0.0f)));
		}
	}
}

bool Triangle::Intersect(Ray ray, Intersection& isect) const {
	Vector3f p0 = mPositions[0];
	Vector3f p1 = mPositions[1];
	Vector3f p2 = mPositions[2];

	Vector3f e1 = p1 - p0;
	Vector3f e2 = p2 - p0;
	Vector3f s = ray.o - p0;

	Vector3f s1 = glm::cross(ray.d, e2);
	Vector3f s2 = glm::cross(s, e1);

	float det = glm::dot(s1, e1);
	if (fabs(det) < 1e-6f) {
		return false;
	}
	float invDet = 1.0f / det;
	float b1 = glm::dot(s1, s) * invDet;
	float b2 = glm::dot(s2, ray.d) * invDet;
	float t = glm::dot(s2, e2) * invDet;
	float b0 = 1 - b1 - b2;
	if (t < ray.mint || t > ray.maxt) {
		return false;
	}
	if (b1 < 0.0f || b2 < 0.0f || b0 < 0.0f) {
		return false;
	}
	isect.position = ray.o + t * ray.d;
	isect.normal = mNormal;
	isect.shadingNormal = glm::normalize(b0 * mNormals[0] + b1 * mNormals[1] + b2 * mNormals[2]);
	isect.tangent = mTangent;
	isect.uv = GetTexCoord({b0, b1, b2});
	isect.t = t;
	return true;
}

void Triangle::Sample(Vector3f& p, Vector3f& normal, float& pdf) const
{
	p = UniformSampleTriangle(mPositions[0], mPositions[1], mPositions[2]);
	normal = mNormal;
	pdf = 1.0f / mArea;
}

void Triangle::SampleSurface(const Vector3f& b, Vector3f& p, Vector3f& normal) const
{
	p = b.x * mPositions[0] + b.y * mPositions[1] + b.z * mPositions[2];
	const auto n = b.x * mNormals[0] + b.y * mNormals[1] + b.z * mNormals[2];
	normal = glm::dot(n, n) > 1e-8f ? glm::normalize(n) : mNormal;
}

AABB Triangle::GetBounds() const
{
	AABB aabb;
	aabb.min = glm::min(mPositions[0], glm::min(mPositions[1], mPositions[2]));
	aabb.max = glm::max(mPositions[0], glm::max(mPositions[1], mPositions[2]));
	return aabb;
}

Vector3f Triangle::GetCenter() const
{
	return (mPositions[0] + mPositions[1] + mPositions[2]) / 3.0f;
}

// PDE boundary checks use double arithmetic on the renderer's stored vertices.
// A zero-area face has no well-defined projection plane or crossing parity.
bool Triangle::IsValidBoundaryFace() const
{
	const Vector3d a(mPositions[0]), b(mPositions[1]), c(mPositions[2]);
	const Vector3d n = glm::cross(b - a, c - a);
	const double area2 = glm::dot(n, n);
	return std::isfinite(area2) && area2 > 0;
}

// PDE walks need the nearest point on the bounded face, including edges and
// vertices. A plane-only distance could terminate a walk far from the mesh.
Vector3d Triangle::ClosestPoint(const Vector3d& p) const
{
	const Vector3d a(mPositions[0]), b(mPositions[1]), c(mPositions[2]);
	const Vector3d n = glm::cross(b - a, c - a);
	const auto insideEdge = [&](const Vector3d& u, const Vector3d& v) {
		return glm::dot(glm::cross(v - u, p - u), n) >= 0;
	};
	if (insideEdge(a, b) && insideEdge(b, c) && insideEdge(c, a))
		return p - n * (glm::dot(p - a, n) / glm::dot(n, n));

	const auto onSegment = [&](const Vector3d& u, const Vector3d& v) {
		const Vector3d e = v - u;
		return u + e * glm::clamp(glm::dot(p - u, e) / glm::dot(e, e), 0.0, 1.0);
	};
	Vector3d best = onSegment(a, b);
	for (const auto& q : {onSegment(b, c), onSegment(c, a)})
	{
		if (glm::dot(q - p, q - p) < glm::dot(best - p, best - p))
			best = q;
	}
	return best;
}

// PDE parity casts a ray along +X. Orient the projected triangle consistently,
// then give each shared edge a half-open test so a diagonal counts only once.
bool Triangle::CrossesPositiveX(const Vector3d& p) const
{
	const Vector3d a(mPositions[0]);
	Vector3d b(mPositions[1]), c(mPositions[2]);
	Vector3d n = glm::cross(b - a, c - a);
	if (n.x == 0)
		return false; // Parallel to the ray.
	if (n.x < 0)
	{
		std::swap(b, c);
		n = -n;
	}
	if (glm::dot(n, a - p) <= 0)
		return false; // Plane intersection behind the ray origin.

	const auto covered = [&](const Vector3d& u, const Vector3d& v) {
		// Evaluate the determinant in the same vertex order on both faces,
		// even for a ray that misses an edge by a rounding error.
		const bool forward = u.z < v.z || (u.z == v.z && u.y < v.y);
		const auto& start = forward ? u : v;
		const auto& end = forward ? v : u;
		const double side = (end.y - start.y) * (p.z - start.z)
		                  - (end.z - start.z) * (p.y - start.y);
		return forward ? side >= 0 : side < 0;
	};
	return covered(a, b) && covered(b, c) && covered(c, a);
}
