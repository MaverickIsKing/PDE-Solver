#pragma once

#include "FlatBoundary.h"
#include <glm/glm.hpp>
#include <string>
#include <vector>

struct AABB {
    glm::dvec3 min, max;
};

// Own the closed PDE boundary in one layout shared by CPU queries and CUDA.
// Input from a triangle vector must already have closed topology.
class BVH {
public:
    explicit BVH(std::vector<FlatTriangle> triangles);
    static BVH fromObj(const std::string& path);

    // The walk radius is the distance to the mesh. The nearest point also
    // supplies the Dirichlet data when the walk enters the epsilon shell.
    double ClosestPoint(const glm::dvec3& p, glm::dvec3& nearest) const;
    bool Contains(const glm::dvec3& p) const; // For points away from the surface.
    const FlatBoundary& FlattenBoundary() const { return boundary; }
    AABB GetBounds() const;

private:
    FlatBoundary boundary;
    void build(int begin, int count);
    void closestNode(int index, const glm::dvec3& p, double& best2, glm::dvec3& nearest) const;
};
