#define TINYOBJLOADER_IMPLEMENTATION
#include "tiny_obj_loader.h"
#include "SceneObject.h"
#include "Triangle.h"
#include <fstream>
#include <map>
#include <stdexcept>


SceneObject::~SceneObject()
{
	// Placement new constructs the primitives in mPrimitivePool.
	// Run their destructors before the pool frees the backing storage.
	for (Primitive* pPrimitive : mPrimitives)
		pPrimitive->~Primitive();
}

bool SceneObject::Intersect(Ray ray, Intersection& isect) const
{
	bool hit = false;
	for (const auto& primitive : mPrimitives) {
		if (primitive->Intersect(ray, isect)) {
			ray.maxt = isect.t;
			hit = true;
		}
	}
	return hit;
}

void SceneObject::Sample(Vector3f& p, Vector3f& normal, float& pdf)
{
	// choose a primitive randomly
	int index = RandomInt(0, mPrimitives.size() - 1);
	mPrimitives[index]->Sample(p, normal, pdf);

	float totalArea = 0.0f;
	for (Primitive* mPrimitive : mPrimitives)
	{
		totalArea += mPrimitive->getArea();
	}
	float div = std::max(1e-5f, totalArea);
	pdf = pdf * mPrimitives[index]->getArea() / div;
}

// Count edges by position index. A seam in normals or texture coordinates
// does not open the PDE domain. This check cannot detect self-intersections.
static void CheckBoundary(const std::vector<tinyobj::shape_t>& shapes, size_t vertices)
{
	std::map<std::pair<int, int>, unsigned> incidence;
	for (const auto& shape : shapes) {
		const auto& mesh = shape.mesh;
		size_t offset = 0;
		for (auto count : mesh.num_face_vertices) {
			if (count != 3)
				throw std::runtime_error("PDE boundary requires triangulated faces");
			for (size_t j = 0; j < 3; ++j) {
				const int a = mesh.indices.at(offset + j).vertex_index;
				const int b = mesh.indices.at(offset + (j + 1) % 3).vertex_index;
				if (a < 0 || size_t(a) >= vertices || a == b)
					throw std::runtime_error("Invalid PDE boundary vertex index");
				++incidence[std::minmax(a, b)];
			}
			offset += 3;
		}
	}
	if (incidence.empty())
		throw std::runtime_error("No triangles in PDE boundary");
	for (const auto& edge : incidence)
		if (edge.second != 2)
			throw std::runtime_error("PDE mesh must be closed with two faces per edge. Check holes or split vertices.");
}

void SceneObject::CreatePrimitivesFromMesh(const std::string& meshFilePath, bool requireClosed)
{
	tinyobj::attrib_t attrib;
	std::vector<tinyobj::shape_t> shapes;
	std::vector<tinyobj::material_t> materials;

	std::string warn;
	std::string err;

	// A closed PDE boundary only needs vertex positions and face indices.
	// Keep the original OBJ loading path for general ray queries.
	bool ret;
	if (requireClosed)
	{
		std::ifstream file(meshFilePath);
		if (!file)
			throw std::runtime_error("Cannot open PDE mesh " + meshFilePath);
		ret = tinyobj::LoadObj(&attrib, &shapes, &materials, &warn, &err, &file, nullptr, true, false);
		if (!ret || !err.empty())
			throw std::runtime_error("Cannot load PDE mesh " + meshFilePath + " " + err);
		CheckBoundary(shapes, attrib.vertices.size() / 3);
	}
	else
	{
		ret = tinyobj::LoadObj(&attrib, &shapes, &materials, &warn, &err, meshFilePath.c_str());
	}

	if (!requireClosed && !warn.empty())
	{
		std::cout << warn << std::endl;
	}

	if (!err.empty())
	{
		std::cout << err << std::endl;
	}

	if (!ret)
	{
		return;
	}

	// loop over shapes (objs "o")
	for (std::size_t s = 0; s < shapes.size(); ++s)
	{
		// loop over faces (each one is a triangle)
		std::size_t index_offset = 0;
		for (std::size_t f = 0; f < shapes[s].mesh.num_face_vertices.size(); ++f)
		{
			std::size_t fv = std::size_t(shapes[s].mesh.num_face_vertices[f]);
			if (fv != 3 || index_offset + fv > shapes[s].mesh.indices.size())
				throw std::runtime_error("Invalid triangulated OBJ face.");

			Vector3f positions[3] = {};
			Vector3f normals[3] = {Vector3f(0), Vector3f(0), Vector3f(0)};
			Vector2f texcoords[3] = {Vector2f(0), Vector2f(0), Vector2f(0)};

			for (std::size_t v = 0; v < 3; ++v)
			{
				// vertices (triangles)
				tinyobj::index_t idx = shapes[s].mesh.indices[index_offset + v];
				if (idx.vertex_index < 0 || size_t(idx.vertex_index) >= attrib.vertices.size() / 3 ||
				    (!requireClosed && idx.normal_index >= 0 && size_t(idx.normal_index) >= attrib.normals.size() / 3) ||
				    (!requireClosed && idx.texcoord_index >= 0 && size_t(idx.texcoord_index) >= attrib.texcoords.size() / 2))
					throw std::runtime_error("Invalid OBJ position, normal or texture index.");
				positions[v].x = attrib.vertices[3 * std::size_t(idx.vertex_index) + 0];
				positions[v].y = attrib.vertices[3 * std::size_t(idx.vertex_index) + 1];
				positions[v].z = attrib.vertices[3 * std::size_t(idx.vertex_index) + 2];

				// check if there is normal ( >=0; no normal if < 0)
				if (!requireClosed && idx.normal_index >= 0)
				{
					normals[v].x = attrib.normals[3 * std::size_t(idx.normal_index) + 0];
					normals[v].y = attrib.normals[3 * std::size_t(idx.normal_index) + 1];
					normals[v].z = attrib.normals[3 * std::size_t(idx.normal_index) + 2];
				}

				// check if there is texcoord ( >=0; no texcoord if < 0)
				if (!requireClosed && idx.texcoord_index >= 0)
				{
					texcoords[v].x = attrib.texcoords[2 * std::size_t(idx.texcoord_index) + 0];
					texcoords[v].y = attrib.texcoords[2 * std::size_t(idx.texcoord_index) + 1];
				}
			}
			index_offset += fv;
			CreatePrimitive<Triangle>(positions, texcoords, normals);
		}
	}

}

AABB SceneObject::GetBounds() const
{
	AABB aabb;
	for (const Primitive* pPrimitive : mPrimitives)
	{
		AABB bounds = pPrimitive->GetBounds();
		aabb.min = glm::min(aabb.min, bounds.min);
		aabb.max = glm::max(aabb.max, bounds.max);
	}
	return aabb;
}
