#include "BVH.h"
#define TINYOBJLOADER_USE_DOUBLE
#define TINYOBJLOADER_IMPLEMENTATION
#include "tiny_obj_loader.h"
#include <algorithm>
#include <fstream>
#include <map>
#include <stdexcept>
#include <utility>

BVH BVH::fromObj(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open PDE mesh " + path);
    tinyobj::attrib_t attrib;
    std::vector<tinyobj::shape_t> shapes;
    std::vector<tinyobj::material_t> materials;
    std::string warning, error;
    // PDE domains only use geometry. With no material reader, imported OBJs
    // cannot pull in unrelated textures or require an accompanying MTL file.
    if (!tinyobj::LoadObj(&attrib,&shapes,&materials,&warning,&error,&file,nullptr,true,false)
        || !error.empty())
        throw std::runtime_error("Cannot load PDE mesh " + path + " " + error);

    // Count edges by position index so split normals or UVs on a seam are fine.
    // This catches holes and nonmanifold edges, but not self-intersections.
    std::map<std::pair<int,int>,unsigned> incidence;
    std::vector<FlatTriangle> faces;
    for (const auto& shape : shapes) {
        const auto& mesh = shape.mesh;
        std::size_t offset = 0;
        for (auto count : mesh.num_face_vertices) {
            if (count != 3) throw std::runtime_error("OBJ triangulation failed");
            FlatTriangle face{};
            double* vertices[] = {face.a,face.b,face.c};
            for (std::size_t j=0; j<3; ++j) {
                const int a = mesh.indices.at(offset+j).vertex_index;
                const int b = mesh.indices.at(offset+(j+1)%3).vertex_index;
                if (a < 0 || std::size_t(a) >= attrib.vertices.size()/3 || a == b)
                    throw std::runtime_error("Invalid PDE boundary vertex index");
                ++incidence[std::minmax(a,b)];
                for (int k=0; k<3; ++k)
                    vertices[j][k] = attrib.vertices[3*std::size_t(a)+k];
            }
            faces.push_back(face);
            offset += 3;
        }
    }
    if (faces.empty()) throw std::runtime_error("No triangles in PDE boundary");
    for (const auto& edge : incidence)
        if (edge.second != 2)
            throw std::runtime_error("PDE mesh must be closed with two faces per edge. Check holes or split vertices.");
    return BVH(std::move(faces));
}
