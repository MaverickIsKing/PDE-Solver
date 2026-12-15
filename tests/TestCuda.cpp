#include "BVH.h"
#include "CudaWalks.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using pde::BoundaryKind;
using pde::Point;

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void near(double value, double expected, double tolerance, const char* name) {
    if (!(std::abs(value-expected) <= tolerance))
        throw std::runtime_error(std::string(name) + " expected " + std::to_string(expected)
                                 + ", got " + std::to_string(value));
}

void compare(const BVH& cube, BoundaryKind kind, pde::Options options) {
    // Six interior queries need five probes because the origin probe covers
    // the first point. A budget of 8193 splits a group across the 32768-path
    // WoS and 4096-path WoP batches. Interleave boundary and shell points.
    const bool probes = options.method == pde::Method::Probes;
    const std::vector<Point> points{
        {0.1,0.2,0.31}, {-1,0,0}, {0,0,0}, {-0.8,0.5,0.3},
        {0,0,-0.9998}, {0.3,0.8,-0.65}, {0.2,-0.1,0.86}, {0.65,0,0}
    };
    const auto exact = [kind](const Point& p) {
        return pde::benchmarkValue(kind,p.x,p.y,p.z);
    };
    const auto cpu = pde::solve(cube, {exact, pde::benchmarkSource(kind)}, points, options);
    const auto gpu = pde::solveCuda(cube, points, options, kind);
    check(cpu.values.size() == points.size() && gpu.values.size() == points.size(),
          "Missing solution entries");
    check(cpu.paths == (probes ? 5ULL : 6ULL)*options.walks && gpu.paths == cpu.paths,
          "Incorrect path count");
    check(cpu.probes == (probes ? 5u : 0u) && gpu.probes == cpu.probes,
          "Incorrect probe count");
    if (probes) {
        check(cpu.startsOnly.size() == points.size() && gpu.startsOnly.size() == points.size(),
              "Missing probe comparison");
        // The streams are independent, so the number of reused exits can differ.
        check(cpu.reused > 0 && gpu.reused > 0, "Expected intermediate probe exits");
        if (kind != BoundaryKind::Constant)
            check(gpu.values != gpu.startsOnly, "Reused exits did not affect the solution");
    } else {
        check(gpu.reused == 0 && gpu.startsOnly.empty(), "Unexpected probe data in WoS");
    }

    // Independent random streams should reproduce the same solution within
    // sampling error. Boundary values and constant fields have zero variance.
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double tolerance = (kind == BoundaryKind::Constant || i == 1 || i == 4)
                                 ? 1e-12 : 0.04;
        const double target = exact(i == 4 ? Point(0,0,-1) : points[i]);
        near(cpu.values[i], target, tolerance, "CPU vs exact");
        near(gpu.values[i], target, tolerance, "CUDA vs exact");
        near(gpu.values[i], cpu.values[i], tolerance, "CUDA vs CPU");
        if (probes) {
            near(cpu.startsOnly[i], target, tolerance, "Initial CPU samples vs exact");
            near(gpu.startsOnly[i], target, tolerance, "Initial CUDA samples vs exact");
            near(gpu.startsOnly[i], cpu.startsOnly[i], tolerance, "Initial CUDA vs CPU");
        }
    }

    // Require reproducibility only within a backend on this device.
    if (kind == BoundaryKind::Harmonic) {
        const auto repeat = pde::solveCuda(cube, points, options, kind);
        check(repeat.values == gpu.values && repeat.startsOnly == gpu.startsOnly &&
              repeat.reused == gpu.reused, "Same CUDA seed gave different results");
        ++options.seed;
        const auto other = pde::solveCuda(cube, points, options, kind);
        check(other.values != gpu.values, "CUDA ignored the seed");
    }
}

void rejected(const BVH& cube, Point point, pde::Options options) {
    try {
        pde::solveCuda(cube, {point}, options, BoundaryKind::Constant);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("CUDA accepted an invalid request");
}
} // namespace

int main(int argc, char** argv) try {
    check(argc == 2, "Pass meshes/cube.obj as the CUDA test fixture");
    std::string reason;
    bool noDevice = false;
    if (!pde::cudaAvailable(reason, &noDevice)) {
        if (!noDevice) throw std::runtime_error("CUDA initialization failed: " + reason);
        std::cout << "Skipping CUDA tests: " << reason << '\n';
        return 77; // CTest SKIP_RETURN_CODE
    }
    const BVH cube = BVH::fromObj(argv[1]);

    pde::Options options;
    options.walks = 8193;
    options.seed = 314159;
    for (auto method : {pde::Method::Spheres, pde::Method::Probes}) {
        options.method = method;
        for (auto kind : {BoundaryKind::Constant, BoundaryKind::Harmonic, BoundaryKind::Poisson})
            compare(cube, kind, options);
        rejected(cube, {2,0,0}, options);
    }
    std::cout << "CPU and CUDA WoS and WoP comparisons passed.\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << "CUDA test failed: " << e.what() << '\n';
    return 1;
}
