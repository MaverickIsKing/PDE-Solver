#pragma once

#include <type_traits>
#include <vector>

// CUDA and CPU share these pointer-free records. Upload the two arrays
// separately, since std::vector itself owns host memory.
struct FlatTriangle {
    double a[3], b[3], c[3];
};

struct FlatNode {
    double lo[3], hi[3];
    int begin, count; // Leaves refer to [begin, begin + count). Interiors have count zero.
    int escape;       // First array index after this subtree, or nodes.size() at the root.
};

static_assert(std::is_trivially_copyable_v<FlatTriangle> && std::is_trivially_copyable_v<FlatNode>);

struct FlatBoundary {
    std::vector<FlatNode> nodes;
    std::vector<FlatTriangle> triangles;
};
