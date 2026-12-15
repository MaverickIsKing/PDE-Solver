#pragma once

#include "FlatBoundary.h"

// Isolate the CUDA kernel from GLM and the host BVH containers.
// These functions can also be checked directly with an ordinary C++ compiler.
#ifdef __CUDACC__
#define WALK_HD __host__ __device__
#else
#define WALK_HD
#endif

namespace pde::cuda_detail {
struct Vec { double x, y, z; };
struct Origin { Vec p, foot; };

WALK_HD inline Vec load(const double* a) { return {a[0], a[1], a[2]}; }
WALK_HD inline Vec operator+(Vec a, Vec b) { return {a.x+b.x, a.y+b.y, a.z+b.z}; }
WALK_HD inline Vec operator-(Vec a, Vec b) { return {a.x-b.x, a.y-b.y, a.z-b.z}; }
WALK_HD inline Vec operator*(Vec a, double k) { return {a.x*k, a.y*k, a.z*k}; }
WALK_HD inline double dot(Vec a, Vec b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
WALK_HD inline Vec cross(Vec a, Vec b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
WALK_HD inline double square(Vec a) { return dot(a,a); }

WALK_HD inline Vec projectSegment(Vec p, Vec a, Vec b) {
    const Vec edge = b-a;
    const double t = dot(p-a,edge)/square(edge);
    return a + edge*(t < 0 ? 0 : t > 1 ? 1 : t);
}

// Validated nondegenerate triangles allow a face projection followed, when
// necessary, by closest-point tests on the three bounded edges.
WALK_HD inline Vec projectTriangle(Vec p, const FlatTriangle& t) {
    const Vec a = load(t.a), b = load(t.b), c = load(t.c);
    const Vec n = cross(b-a,c-a);
    if (dot(cross(b-a,p-a),n) >= 0 && dot(cross(c-b,p-b),n) >= 0 &&
        dot(cross(a-c,p-c),n) >= 0)
        return p - n*(dot(p-a,n)/square(n));

    const Vec ab = projectSegment(p,a,b), bc = projectSegment(p,b,c);
    const Vec ca = projectSegment(p,c,a);
    const Vec best = square(p-ab) <= square(p-bc) ? ab : bc;
    return square(p-best) <= square(p-ca) ? best : ca;
}

WALK_HD inline double gap(double x, double lo, double hi) {
    return x < lo ? lo-x : x > hi ? x-hi : 0;
}

// Every walk carries a known point on the mesh from the previous step.
// Its distance supplies an upper bound, so even the first node can be pruned.
WALK_HD inline double closestSquared(Vec p, Vec& foot, const FlatNode* nodes,
                                     const FlatTriangle* triangles) {
    double best = square(p-foot);
    for (int i=0; i<nodes[0].escape;) {
        const FlatNode& node = nodes[i];
        const Vec delta{gap(p.x,node.lo[0],node.hi[0]),
                        gap(p.y,node.lo[1],node.hi[1]),
                        gap(p.z,node.lo[2],node.hi[2])};
        if (square(delta) >= best) {
            i = node.escape; // Skip the entire subtree without a per-thread stack.
            continue;
        }
        for (int j=0; j<node.count; ++j) {
            const Vec q = projectTriangle(p,triangles[node.begin+j]);
            const double d2 = square(p-q);
            if (d2 < best) { best = d2; foot = q; }
        }
        ++i; // Descend into a child or continue past a leaf.
    }
    return best;
}
} // namespace pde::cuda_detail
#undef WALK_HD
