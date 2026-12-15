#pragma once

#include "ProbeData.h"
#include <cmath>

#ifdef __CUDACC__
#define PROBE_HD __host__ __device__
#define PROBE_WALK __device__
#else
#define PROBE_HD
#define PROBE_WALK
#endif

namespace pde::cuda_detail {
// Borrow device pointers in a kernel, or regular array pointers in CPU tests.
struct GridView {
    Vec low, scale;
    const int* offsets;
    const int* ids;
    const Ball* balls;
};
struct ProbeResult {
    int count; // 0 requests replay with more slots, -1 means the step limit.
    double payoff;
};

PROBE_HD inline int cell(double v) {
    return v <= 0 ? 0 : v >= 47 ? 47 : static_cast<int>(v);
}

PROBE_HD inline int findProbe(GridView grid, Vec p) {
    const int bin = 48*cell((p.y-grid.low.y)*grid.scale.y) +
                       cell((p.z-grid.low.z)*grid.scale.z);
    int best = -1;
    double bestRatio = 0.60*0.60;
    for (int k=grid.offsets[bin]; k<grid.offsets[bin+1]; ++k) {
        const int id = grid.ids[k];
        const Ball& b = grid.balls[id];
        const double ratio = square(p-b.center)/(b.radius*b.radius);
        if (ratio < bestRatio) { best = id; bestRatio = ratio; }
    }
    return best;
}

PROBE_HD inline Vec direction(double z, double v) {
    const double phi = 6.283185307179586*v;
    const double s = sqrt(1-z*z > 0 ? 1-z*z : 0);
    return {s*cos(phi), s*sin(phi), z};
}

// Inverse polar CDF of the 3D Poisson kernel, in local unit-ball coordinates.
// This is the same cancellation-resistant expression as the CPU sampler.
PROBE_HD inline Vec poissonDirection(Vec a, double u, double v) {
    const double r = sqrt(square(a)), b = 2*u-1;
    if (r == 0) return direction(b,v);
    const Vec w = a*(1/r);
    Vec tangent = cross(w, fabs(w.x)<0.8 ? Vec{1,0,0} : Vec{0,1,0});
    tangent = tangent*(1/sqrt(square(tangent)));
    const double t = 1+r*b;
    const double z = (2*b*(1+r*r)+r*(3+b*b+r*r*(b*b-1)))/(2*t*t);
    const Vec d = direction(z < -1 ? -1 : z > 1 ? 1 : z,v);
    return tangent*d.x + cross(w,tangent)*d.y + w*d.z;
}

// Inject the random stream so ordinary C++ tests can exercise the same walk.
// The GPU uses a strided layout, writing adjacent threads' exits together.
template<class Random>
PROBE_WALK inline ProbeResult traceProbe(const FlatNode* nodes, const FlatTriangle* faces,
                                         GridView grid, int start, double epsilon,
                                         BoundaryKind kind, Random& rng, Exit* entries,
                                         int limit, int stride=1) {
    if (limit < 1) return {0,0};
    const Ball& launch = grid.balls[start];
    const double z = 2*rng.unit()-1;
    const Vec n = direction(z,rng.unit());
    entries[0] = {start,n,1,0};
    int count = 1;
    Vec p = launch.center + n*launch.radius;
    Vec foot = load(faces[0].a); // Valid initial upper bound for BVH traversal.
    const double source = benchmarkSource(kind);
    double prefix = 0;
    for (int step=0; step<10000; ++step) {
        const int id = findProbe(grid,p);
        // Inside the inner 60% of a probe, the nearest boundary is at least
        // 40% of its radius away. Skip the BVH only when safely outside epsilon.
        double r = 0;
        if (id < 0 || 0.40*grid.balls[id].radius <= epsilon) {
            r = sqrt(closestSquared(p,foot,nodes,faces));
            if (r <= epsilon)
                return {count,prefix + benchmarkValue(kind,foot.x,foot.y,foot.z)};
        }
        const double u = rng.unit(), v = rng.unit();
        if (id < 0) {
            prefix += source*r*r/6;
            p = p + direction(2*u-1,v)*r;
            continue;
        }
        if (count == limit) return {0,0}; // No incomplete suffix may enter a cache.
        const Ball& ball = grid.balls[id];
        const Vec a = (p-ball.center)*(1/ball.radius);
        const Vec next = poissonDirection(a,u,v);
        const double d = sqrt(square(next-a)), mass = 1-square(a);
        prefix += source*ball.radius*ball.radius*mass/6;
        entries[count*stride] = {id,next,d*d*d/mass,prefix};
        ++count;
        p = ball.center + next*ball.radius;
    }
    return {-1,0};
}
} // namespace pde::cuda_detail
#undef PROBE_WALK
#undef PROBE_HD
