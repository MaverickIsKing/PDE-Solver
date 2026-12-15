#include "BVH.h"
#include "Sampling.h"
#include "Solver.h"
#include "ProbeKernel.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using pde::Method;
using pde::Point;

// Exceptions keep checks active in Visual Studio Release builds as well.
void check(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}

void near(double value, double target, double tolerance, const char* name) {
    if (!(std::abs(value-target) <= tolerance))
        throw std::runtime_error(std::string(name) + " expected " + std::to_string(target)
                                 + ", got " + std::to_string(value));
}

void geometry(const BVH& cube) {
    // The positive-X ray from the origin hits the shared diagonal of two
    // triangles. The parity test must count that hit exactly once.
    check(cube.Contains({0,0,0}), "Cube center should be inside");
    check(!cube.Contains({-2,0,0}), "Ray crossing both cube faces should be outside");
    check(!cube.Contains({0,1.1,0}), "Ray missing cube should be outside");

    Point q;
    near(cube.ClosestPoint({-0.8,0.3,0.2},q), 0.2, 1e-12, "Face distance");
    near(glm::length(q-Point(-1,0.3,0.2)), 0, 1e-12, "Face projection");
    near(cube.ClosestPoint({2,2,0},q), std::sqrt(2.0), 1e-12, "Edge distance");
    near(cube.ClosestPoint({2,2,2},q), std::sqrt(3.0), 1e-12, "Vertex distance");
}

// Validate the CUDA upload layout on every build, even without a GPU.
void flatBoundary(const BVH& cube) {
    const auto flat = cube.FlattenBoundary();
    const int end = static_cast<int>(flat.nodes.size());
    check(end > 1 && flat.nodes[0].escape == end, "Invalid flat root");
    check(flat.triangles.size() == 12, "Incomplete cube export");
    int seen = 0;
    for (int i = 0; i < end; ++i) {
        const auto& node = flat.nodes[i];
        check(i < node.escape && node.escape <= end, "Invalid subtree escape");
        if (node.count == 0) {
            const int right = flat.nodes.at(i+1).escape;
            check(right < node.escape && flat.nodes.at(right).escape == node.escape,
                  "Child subtrees must fill their parent");
            continue;
        }
        check(node.escape == i+1 && node.begin == seen, "Invalid leaf layout");
        for (int j = 0; j < node.count; ++j) {
            const auto& t = flat.triangles.at(seen++);
            for (const double* v : {t.a, t.b, t.c})
                for (int k = 0; k < 3; ++k)
                    check(node.lo[k] <= v[k] && v[k] <= node.hi[k], "Vertex outside leaf");
        }
    }
    check(seen == 12, "Missing flat triangle range");

    // Exercise the actual stackless device traversal on the CPU. Carry the
    // previous foot as an upper bound, just as a GPU walk does between hops.
    namespace walk = pde::cuda_detail;
    walk::Vec foot{1,1,1};
    auto compare = [&](Point p) {
        Point nearest;
        const double distance = cube.ClosestPoint(p,nearest);
        const double d2 = walk::closestSquared({p.x,p.y,p.z}, foot,
                                              flat.nodes.data(), flat.triangles.data());
        near(d2, distance*distance, 1e-12, "Stackless squared distance");
        // A cube can have several equally close faces. Verify the returned
        // point by distance and boundary membership rather than tie order.
        const Point q{foot.x,foot.y,foot.z};
        near(glm::length(p-q), distance, 1e-12, "Stackless closest point");
        near(cube.ClosestPoint(q,nearest), 0, 1e-12, "Foot on boundary");
    };
    for (Point p : {Point(2,2,2), Point(-2,2,0), Point(0), Point(0,0,-1)})
        compare(p);
    pde::Sampler rng(17);
    for (int i = 0; i < 256; ++i)
        compare(rng.uniform() * (i/128.0)); // Both sides of the surface.
}

// Run the exact device path routine as ordinary C++. A fixed +X walk in
// the cube visits a second probe, then makes one centered jump to the wall.
void deviceProbePath(const BVH& cube) {
    namespace w = pde::cuda_detail;
    const auto flat = cube.FlattenBoundary();
    const w::Ball balls[] = {{{0,0,0},0.25}, {{0.25,0,0},0.5}};
    const int offsets[] = {0,2}, ids[] = {0,1};
    const w::GridView grid{{0,0,0},{0,0,0},offsets,ids,balls};
    struct Fixed {
        int draw = 0;
        double unit() { return draw++ % 2 == 0 ? 0.5 : 0.0; }
    };
    w::Exit exits[4]{};
    auto trace = [&](int limit) {
        Fixed stream;
        return w::traceProbe(flat.nodes.data(),flat.triangles.data(),grid,0,0.0005,
                             pde::BoundaryKind::Poisson,stream,exits,limit,2);
    };
    check(trace(1).count == 0, "Short exit buffer must request replay");
    const auto result = trace(2);
    check(result.count == 2 && exits[0].probe == 0 && exits[2].probe == 1,
          "Wrong probe path or device stride");
    near(exits[2].invPdf,1,1e-14,"Centered exit weight");
    near(exits[2].prefix,0.125,1e-14,"Poisson prefix");
    const double wall = pde::benchmarkValue(pde::BoundaryKind::Poisson,1,0,0);
    near(result.payoff-exits[2].prefix,wall+0.03125,1e-14,"Source after the probe exit");

    // At a noncentral start, harmonic measure must reproduce linear functions.
    const w::Vec a{-0.4,0.16,0.1};
    w::Vec sum{};
    std::mt19937_64 draws(9);
    constexpr int count = 32768;
    for (int i=0; i<count; ++i) {
        const double u = static_cast<double>(draws() >> 11)*0x1.0p-53;
        const double v = static_cast<double>(draws() >> 11)*0x1.0p-53;
        const auto n = w::poissonDirection(a,u,v);
        near(w::square(n),1,1e-12,"Device exit radius");
        sum = sum + n;
    }
    near(std::sqrt(w::square(sum*(1.0/count)-a)),0,0.018,"Device exit mean");
}

void sampling() {
    pde::Sampler sampler(1729);
    constexpr int count = 65536;
    // Harmonic measure reproduces every harmonic polynomial. These moments
    // detect a centered-only sampler, a flipped axis or an incorrect CDF.
    for (Point a : {Point(0), Point(0.24,-0.32,0.3), Point(-0.55,0,0)}) {
        Point mean(0);
        double second = 0;
        for (int i = 0; i < count; ++i) {
            const Point n = sampler.exit(a);
            near(glm::length(n), 1, 1e-12, "Exit radius");
            mean += n;
            second += n.x*n.x - n.y*n.y;
        }
        near(glm::length(mean/double(count)-a), 0, 0.018, "Mean exit point");
        near(second/count, a.x*a.x-a.y*a.y, 0.015, "Harmonic second moment");
    }
}

void boundary(const BVH& cube, pde::Options options) {
    const pde::Problem linear{[](const Point& p) { return p.x; }};
    options.epsilon = 0.001;
    auto result = pde::solve(cube, linear, {{-1,0,0}, {0.9996,0,0}}, options);
    check(result.values.size() == 2, "Missing boundary results");
    near(result.values[0], -1, 1e-12, "Dirichlet boundary");
    near(result.values[1], 1, 1e-12, "Epsilon shell projection");

    bool rejected = false;
    try {
        pde::solve(cube, linear, {{2,0,0}}, options);
    } catch (const std::exception&) {
        rejected = true;
    }
    check(rejected, "Exterior points must be rejected");
}

void fields(const BVH& cube, pde::Options options) {
    // A mix of probe centers and off-center queries also checks output order.
    const std::vector<Point> points{{0.25,-0.2,0.1}, {0.7,0,0}, {0,0,0}, {-0.65,0,0}};
    const bool probes = options.method == Method::Probes;
    const pde::Problem constant{[](const Point&) { return 2.0; }};
    auto flat = pde::solve(cube, constant, points, options);
    check(flat.values.size() == points.size(), "Missing constant field values");
    for (double v : flat.values) near(v, 2, 1e-12, "Constant field");

    options.walks = 4096;
    for (double source : {0.0, 3.0}) {
        // In 3D, Laplacian(|x|^2) = 6. The remaining terms are harmonic.
        auto exact = [source](const Point& p) {
            return 0.45+0.25*p.x+0.1*(p.y*p.y-p.z*p.z)-source*glm::dot(p,p)/6;
        };
        const pde::Problem problem{exact, source};
        const auto result = pde::solve(cube, problem, points, options);
        check(result.values.size() == points.size(), "Missing interior results");
        check(result.paths == (probes ? result.probes : points.size()) * options.walks,
              "Incorrect walk budget");
        if (probes) {
            check(result.reused > 0, "Expected intermediate probe exits");
            check(result.startsOnly.size() == points.size(), "Missing paired comparison");
        }
        // Fixed seed, with tolerance for Monte Carlo sampling and shell error.
        for (std::size_t i = 0; i < points.size(); ++i) {
            const double target = exact(points[i]);
            near(result.values[i], target, 0.04, "Manufactured solution");
            if (probes) near(result.startsOnly[i], target, 0.04, "Starts-only solution");
        }
        if (source == 0) {
            const auto repeat = pde::solve(cube, problem, points, options);
            check(result.values == repeat.values && result.startsOnly == repeat.startsOnly,
                  "Same seed must reproduce the same solution");
        }
    }
}
} // namespace

int main(int argc, char** argv) try {
    check(argc == 2, "Pass meshes/cube.obj as the test fixture");
    const BVH cube = BVH::fromObj(argv[1]);
    geometry(cube);
    flatBoundary(cube);
    deviceProbePath(cube);
    sampling();
    for (Method method : {Method::Spheres, Method::Probes}) {
        pde::Options options;
        options.method = method;
        boundary(cube, options);
        fields(cube, options);
    }
    std::cout << "Cube geometry, sampling, WoS and WoP tests passed.\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << "PDE test failed: " << e.what() << '\n';
    return 1;
}
