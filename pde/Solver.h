#pragma once

#include <glm/glm.hpp>
#include <cstdint>
#include <functional>
#include <vector>

class BVH;

namespace pde {
using Point = glm::dvec3;
using Field = std::function<double(const Point&)>;

// Solve -Laplacian(u) = source in a closed 3D domain with u = boundary on its
// surface. A constant source permits exact integration over each visited ball.
struct Problem {
    Field boundary;
    double source = 0.0;
};

enum class Method { Spheres, Probes };

struct Options {
    Method method = Method::Probes;
    int walks = 32;             // Per query for WoS, per probe for WoP.
    double epsilon = 0.0005;    // Distance to the boundary in mesh units.
    std::uint64_t seed = 1;
};

struct Result {
    std::vector<double> values;       // In input order.
    std::vector<double> startsOnly;   // WoP comparison on the same walks.
    std::size_t probes = 0;
    std::uint64_t paths = 0;
    std::uint64_t reused = 0;         // Intermediate probe exits, not independent walks.
};

// Use a validated triangle BVH. The caller owns the surface for the entire
// solve. Query points can be anywhere in the interior or on the boundary.
Result solve(const BVH& domain, const Problem& problem,
             const std::vector<Point>& points, const Options& options = {});
} // namespace pde
